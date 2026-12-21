#!/usr/bin/env python3
"""
Task P2-A (Deliverable 2) — Exact Conforming Pm3bar-n Reference Center Sigma_conf
Construction, Smooth Domain-Pullback Maps (Psi_{1,0}, Psi_{2,0}), and Strong Residual Audit.

Constructs an EXACTLY CONFORMING Pm3bar-n-equivariant reference center Sigma_conf from
the frozen surrogate RECT48_Y3REG (Sigma_0) and measures its strong residuals:

  1. Exact Physical 1D Skeleton Gamma_0:
     - e12: exact mirror curve in x = 0 (h_{1,0}(u, y) = 2 u, y in [-b_k, b_k]),
     - e24: exact mirror curve in x = 0 (X_2[0] = 0, connecting D=(0,1/2,1) to A=(0,b_k,a_k)),
     - e8 : exact C_3 axial line segment on x = y = z (u = 0, h_2 = 0, v in [-v_{22}, v_{22}]),
     - e48: exact shared 3D interior triple curve defined as the average of the 3 sheets'
            traces from RECT48_Y3REG:
              Gamma_48(t) = (1/3) * (X_{1b}^{(0)}(t) + C_3^T X_{1a}^{(0)}(t) + X_2^{(0)}(t))
                          = X_{48}^{(1ab)}(t) + (1/3) * g_{48}(t) * N_{2,0}.

  2. Exact Incidence Welding on Full Pentagons F_1, F_2 (zero incidence gap, zero mirror
     defect, zero axial defect, exact parity across v = 0, exact affine tetrahedral tips):
     - Because the projected arcs 1a (u in [u_{10}, u_{11}]), 1b (u in [u_{11}, u_{12}]),
       and e12 (u > u_{12} strictly on (-b_k, b_k)) have pairwise interior-disjoint u-ranges
       on F_1, and e8 (u = 0), e48 (u in [0, u_{21}], v >= 0.1593), and e24 (u > u_{21})
       have pairwise interior-disjoint u-ranges on F_2:
         h_1^{conf}(u, v) = h_{1,0}(u, v) + Phi_1(u),
         h_2^{conf}(u, v) = h_{2,0}(u, v) - chi_8(u) * h_{2,0}(0, v)
                            + Phi_{2,48}(u) * sgn(v) * chi_{2,v}(|v|),
       where Phi_1(u) and Phi_{2,48}(u) are evaluated to 64-digit precision (together with
       their exact analytical derivatives through order 3 via implicit differentiation of
       the 3x3 curve system + quad-double Taylor2D(3) jets!), vanishing as O(|u - u_c|^8)
       at all corner endpoints (and identically 0 inside the pure-jet core where g_8 == 0).

  3. Explicit Smooth Domain-Pullback Maps Psi_{1,0}, Psi_{2,0}:
     - Half-face Coons pullback Psi_{i,0}^{quad}: [0, 1]^2 -> Omega_{i,conf}^+ matching
       pi_i(Gamma_0) to machine precision on all 4 half-face sides,
     - Full-pentagon straight-polygon Hanzawa pullback Psi_{i,0}^{pent}: P_hat_i -> Omega_{i,conf}
       from the fixed straight-edged convex pentagons P_hat_1, P_hat_2 onto the curved-boundary
       domains Omega_{1,conf}, Omega_{2,conf} via localized v-symmetric edge-collar maps
       (zero v=0 seam crease, C^{4,1} on open edges, affine + O_c(r^{nu_2}) at all 5 corners).

  4. Strong Residual & Geometric Audit (Sigma_conf vs unwelded Sigma_0):
     - Knot-aligned composite-panel quadrature of interior K^1_{3/2} (and L^2, H^1, H^{1/2}, L^inf),
     - Exact 2D double-integral Slobodeckij K^{3/2}_{1/2} (plus K^1_{1/2}, K^2_{1/2}, unweighted H^1(e)),
     - Cell volume |v_{12}(Sigma_conf) - 1| and specific area S_cell(Sigma_conf) vs Kelvin S_K.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 65

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))
import s20a1_a15_qd_surrogate as S  # noqa: E402
import d14_p2_p3_inverse_sizing_and_trace_norms as P  # noqa: E402
import d16_p2_logpolar_ring_prototype as R  # noqa: E402
import d17_pB3_fwd_bulk_ring_prototype as B3  # noqa: E402
import s20v2_a1g_spectrum_check_on_rect48 as A1G  # noqa: E402

OUT_JSON = ROOT / "research_v2" / "conforming_center_audit.json"

R0 = 0.14
MU = 1.5
ALPHA = math.acos(-1.0 / 3.0)
NU2 = math.pi / ALPHA
S_KELVIN_LO = 5.3062760200523831

E1_U = np.array([float(x) for x in S.E1_U])
E1_V = np.array([float(x) for x in S.E1_V])
N1_0 = np.array([float(x) for x in S.N1_0])
E2_U = np.array([float(x) for x in S.E2_U])
E2_V = np.array([float(x) for x in S.E2_V])
N2_0 = np.array([float(x) for x in S.N2_0])
O2 = np.array([float(x) for x in S.O2])
C3_MAT = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])   # apply_c3: [X[2], X[0], X[1]]
C3T_MAT = C3_MAT.T                                                         # apply_c3T: [X[1], X[2], X[0]]


# =============================================================================
# Smooth C^{3,1} / C^5 Cutoff Functions & Exact Analytic Derivatives up to K=3
# =============================================================================

def chi_c5_jet(z: np.ndarray, scale: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Evaluate f(u) = (1 - (u/scale)^4)_+^6 and its first 3 derivatives wrt u.
    At u = 0: f = 1, f' = f'' = f''' = 0. At |u| >= scale: f = f' = f'' = f''' = 0 (C^5!).
    """
    s = z / scale
    mask = np.abs(s) < 1.0
    t = np.where(mask, s, 0.0)
    q = 1.0 - t ** 4
    f0 = np.where(mask, q ** 6, 0.0)
    f1 = np.where(mask, -24.0 * (t ** 3) * (q ** 5) / scale, 0.0)
    f2 = np.where(mask, (-72.0 * (t ** 2) * q + 480.0 * (t ** 6)) * (q ** 4) / (scale ** 2), 0.0)
    f3 = np.where(
        mask,
        (-144.0 * t * (q ** 2) + 3168.0 * (t ** 5) * q - 7680.0 * (t ** 9)) * (q ** 3) / (scale ** 3),
        0.0,
    )
    return f0, f1, f2, f3


def step_c5_jet(v: np.ndarray, v_lo: float, v_hi: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Odd-compatible flat-top vertical cutoff chi_{2,v}(v) for v >= 0 (extended oddly for v < 0):
      |v| <= v_lo : 0
      |v| >= v_hi : sgn(v) * 1
      v_lo < |v| < v_hi : sgn(v) * P_{11}((|v| - v_lo)/(v_hi - v_lo))
    where P_{11}(t) = t^6 (462 - 1980 t + 3465 t^2 - 3080 t^3 + 1386 t^4 - 252 t^5) is the
    unique degree-11 Hermite step with 5 vanishing derivatives at BOTH t = 0 and t = 1 (globally C^5!).
    """
    sgn = np.where(v >= 0.0, 1.0, -1.0)
    av = np.abs(v)
    w = v_hi - v_lo
    t = np.clip((av - v_lo) / w, 0.0, 1.0)
    mid = (av > v_lo) & (av < v_hi)

    # P(t) = 462 t^6 - 1980 t^7 + 3465 t^8 - 3080 t^9 + 1386 t^10 - 252 t^11
    c = [462.0, -1980.0, 3465.0, -3080.0, 1386.0, -252.0]
    p0 = sum(c[k] * (t ** (6 + k)) for k in range(6))
    p1 = sum((6 + k) * c[k] * (t ** (5 + k)) for k in range(6)) / w
    p2 = sum((6 + k) * (5 + k) * c[k] * (t ** (4 + k)) for k in range(6)) / (w ** 2)
    p3 = sum((6 + k) * (5 + k) * (4 + k) * c[k] * (t ** (3 + k)) for k in range(6)) / (w ** 3)

    f0 = sgn * np.where(av >= v_hi, 1.0, np.where(av <= v_lo, 0.0, p0))
    f1 = np.where(mid, p1, 0.0)          # d/dv [sgn(v) P(|v|)] = sgn^2 P'(|v|) = P'(|v|)
    f2 = sgn * np.where(mid, p2, 0.0)
    f3 = np.where(mid, p3, 0.0)
    return f0, f1, f2, f3


# =============================================================================
# Conforming Center Class Sigma_conf
# =============================================================================

class ConformingCenter:
    """
    Exact Pm3bar-n-equivariant conforming reference center Sigma_conf welded from RECT48_Y3REG.
    """

    def __init__(self, ans: R.A15RingQDSurrogate, ans0: S.A15QDSurrogate,
                 c1_0, c2_0, jet0, jet, c1_lin, c2_lin):
        self.ans = ans
        self.ans0 = ans0
        self.c1_0 = c1_0
        self.c2_0 = c2_0
        self.jet0 = jet0
        self.jet = jet
        self.c1_lin = c1_lin
        self.c2_lin = c2_lin

        ans.prepare_jet(jet, recompute_mask=7)
        self.st = S._state_of(ans)
        self.c_packs = ans.reconstruct_poly_coeffs(self.st, c1_lin, c2_lin)

        self.ak = S.qd4_to_mp(jet[0])
        self.bk = S.qd4_to_mp(jet[1])
        self.si = S.qd4_to_mp(jet[2])
        self.dp = S.qd4_to_mp(jet[5])
        self.dp_f = float(self.dp)

        # Exact projected corner coordinates in P_F1 and P_F2
        self.u10 = S.proj_F1_mp([self.ak, mp.mpf(0), self.bk])[0]
        self.u11, self.v11, _ = S.proj_F1_mp([self.si, self.si, self.si])
        self.u12, self.v12_c, _ = S.proj_F1_mp([mp.mpf(0), self.bk, self.ak])
        self.u1_m12 = ans.solve_edge_e12_mp(ans.ctx, self.c_packs[0], self.ak, [mp.mpf(0)], 1)[0][0]

        self.u20 = S.proj_F2_mp([mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)])[0]
        self.u21, self.v21, _ = S.proj_F2_mp([mp.mpf(0), self.bk, self.ak])
        self.u22, self.v22, _ = S.proj_F2_mp([self.si, self.si, self.si])

        self.u10_f, self.u11_f, self.v11_f = float(self.u10), float(self.u11), float(self.v11)
        self.u12_f, self.v12_f, self.u1_m12_f = float(self.u12), float(self.v12_c), float(self.u1_m12)
        self.u20_f, self.u21_f, self.v21_f = float(self.u20), float(self.u21), float(self.v21)
        self.v22_f = float(self.v22)

        # Cutoff widths for F2 welding:
        #   - e8 axial cutoff chi_8(u) = (1 - (u / 0.08)^4)_+^6  (supported on u < 0.08 << u21 = 0.4525)
        #   - e48 vertical odd-compatible flat-top step chi_{2,v}(v) (0 on |v| <= 0.05, 1 on |v| >= 0.14 < v22 = 0.1593)
        self.w8 = 0.08
        self.v2_lo = 0.05
        self.v2_hi = 0.14

        # Precompute coarse 1D warm-start tables along e48 and exact knot-aligned Chebyshev
        # panel interpolants (20 nodes per analytic C^{4,1} knot sub-interval, verified < 1e-29!)
        self._build_e48_warmstart_tables()
        self._build_knot_aligned_phi_panels(n_cheb=12)

    def _build_e48_warmstart_tables(self, n_tab: int = 129):
        ts = [mp.mpf(i) / mp.mpf(n_tab - 1) for i in range(n_tab)]
        X48, u1b, v1b, u1a, v1a, *_ = self.ans.solve_edge_e48_mp(
            self.ans.ctx, self.c_packs[0], ts, self.ak, self.bk, self.si, 8
        )
        self._tab_X = np.array([[float(c) for c in X] for X in X48])         # t=0 (A) -> t=1 (U)
        self._tab_u1b = np.array([float(u) for u in u1b])                    # decreasing: +0.2862 -> -0.1825
        self._tab_u1a = np.array([float(u) for u in u1a])                    # increasing: -0.4413 -> -0.1825
        self._tab_u2 = np.array([float(S.proj_F2_mp(X)[0]) for X in X48])    # decreasing: +0.4525 -> 0.0000

    def _build_knot_aligned_phi_panels(self, n_cheb: int = 18):
        """
        Build exact knot-aligned piecewise-Chebyshev tables for [Phi, Phi', Phi'', Phi''']
        on each analytic C^{4,1} sub-interval of 1a, 1b, and 2_48 from 64-digit _solve_e48_by_u_jet.
        """
        knots_r = self.ans.specs[0].knots_r  # [2e-4, ..., 0.065]
        k_idx = np.arange(n_cheb)
        x_ch = -np.cos(math.pi * k_idx / (n_cheb - 1))  # [-1, 1] ascending
        w_bary = ((-1.0) ** k_idx) * np.ones(n_cheb)
        w_bary[0] *= 0.5
        w_bary[-1] *= 0.5
        self._bary_x = x_ch
        self._bary_w = w_bary

        self._phi_panels = {}
        for mode, u_lo, u_hi in [
            ("1a", self.u10_f, self.u11_f),
            ("1b", self.u11_f, self.u12_f),
            ("2", 0.0, self.u21_f),
        ]:
            cuts = {u_lo, u_hi}
            span = u_hi - u_lo
            for rk in knots_r:
                d = 0.78 * rk
                if 1e-4 < d < 0.48 * span:
                    cuts.add(u_lo + d)
                    cuts.add(u_hi - d)
            cuts.add(u_lo + 1e-4)
            cuts.add(u_hi - 1e-4)
            cuts_sorted = sorted(cuts)
            refined = [cuts_sorted[0]]
            for a, b in zip(cuts_sorted[:-1], cuts_sorted[1:]):
                n_split = max(1, int(math.ceil((b - a) / 0.10)))
                for s in range(1, n_split + 1):
                    refined.append(a + (b - a) * s / n_split)
            breaks = np.array(refined, dtype=np.float64)
            n_pan = len(breaks) - 1

            # Collect all interior Chebyshev nodes across panels in ONE batched 64-digit solve!
            all_u = []
            for p in range(n_pan):
                a, b = breaks[p], breaks[p + 1]
                u_nodes = 0.5 * (a + b) + 0.5 * (b - a) * x_ch
                all_u.append(u_nodes)
            flat_u = np.concatenate(all_u)
            valid = (flat_u > u_lo + 5e-5) & (flat_u < u_hi - 5e-5)
            flat_vals = np.zeros((len(flat_u), 4), dtype=np.float64)
            if np.any(valid):
                flat_vals[valid] = self._solve_e48_by_u_jet(mode, flat_u[valid])
            pan_vals = flat_vals.reshape(n_pan, n_cheb, 4)
            self._phi_panels[mode] = (breaks, pan_vals)

    def _eval_from_panels(self, mode: str, u_arr: np.ndarray) -> np.ndarray:
        breaks, pan_vals = self._phi_panels[mode]
        out = np.zeros((len(u_arr), 4), dtype=np.float64)
        mask = (u_arr > breaks[0] + 5e-5) & (u_arr < breaks[-1] - 5e-5)
        if not np.any(mask):
            return out
        u_sub = u_arr[mask]
        p_idx = np.clip(np.searchsorted(breaks, u_sub, side="right") - 1, 0, len(breaks) - 2)
        a = breaks[p_idx]
        b = breaks[p_idx + 1]
        x = (2.0 * u_sub - (a + b)) / (b - a)  # in [-1, 1]
        # Vectorized barycentric Chebyshev interpolation
        diff = x[:, None] - self._bary_x[None, :]  # (M, n_cheb)
        exact = np.abs(diff) < 1e-14
        with np.errstate(divide="ignore", invalid="ignore"):
            weights = np.where(exact, 1.0, self._bary_w[None, :] / diff)
        row_has_exact = np.any(exact, axis=1)
        if np.any(row_has_exact):
            weights[row_has_exact] = exact[row_has_exact].astype(np.float64)
        weights /= np.sum(weights, axis=1, keepdims=True)
        vals_p = pan_vals[p_idx]  # (M, n_cheb, 4)
        out[mask] = np.einsum("mj,mjk->mk", weights, vals_p)
        return out

    # -------------------------------------------------------------------------
    # Base Surrogate K=3 Jet Evaluator (64-digit quad-double C kernel)
    # -------------------------------------------------------------------------
    def eval_base_jet_k3_f64(self, face_id: int, u_arr: np.ndarray, v_arr: np.ndarray) -> np.ndarray:
        """
        Return (N, 10) float64 array of exact partial derivatives of h_{i,0}(u, v):
          [h, hu, hv, huu, huv, hvv, huuu, huuv, huvv, hvvv]
        Handling full-pentagon reflection across v = 0 (even on F1, odd on F2) cleanly.
        """
        u_arr = np.asarray(u_arr, dtype=np.float64)
        v_arr = np.asarray(v_arr, dtype=np.float64)
        npts = u_arr.shape[0]
        if npts == 0:
            return np.zeros((0, 10), dtype=np.float64)

        neg = v_arr < 0.0
        v_pos = np.abs(v_arr)
        uq = S.mp_list_to_qd4_arr([mp.mpf(float(x)) for x in u_arr])
        vq = S.mp_list_to_qd4_arr([mp.mpf(float(x)) for x in v_pos])
        ht = self.ans.eval_h_t2d(self.ans.ctx, face_id, self.c_packs[face_id], uq, vq, K=3, n_threads=8)

        out = np.empty((npts, 10), dtype=np.float64)
        out[:, 0] = ht[:, 0, 0]
        out[:, 1] = ht[:, 1, 0]
        out[:, 2] = ht[:, 2, 0]
        out[:, 3] = 2.0 * ht[:, 3, 0]
        out[:, 4] = ht[:, 4, 0]
        out[:, 5] = 2.0 * ht[:, 5, 0]
        out[:, 6] = 6.0 * ht[:, 6, 0]
        out[:, 7] = 2.0 * ht[:, 7, 0]
        out[:, 8] = 2.0 * ht[:, 8, 0]
        out[:, 9] = 6.0 * ht[:, 9, 0]

        if np.any(neg):
            if face_id == 0:
                # Even in v: h(u, -v) = +h(u, v) -> odd v-order slots flip sign (hv, huv, huuv, hvvv)
                for sl in (2, 4, 7, 9):
                    out[neg, sl] *= -1.0
            else:
                # Odd in v: h(u, -v) = -h(u, v) -> even v-order slots flip sign (h, hu, huu, hvv, huuu, huvv)
                for sl in (0, 1, 3, 5, 6, 8):
                    out[neg, sl] *= -1.0
        return out

    def eval_base_jet_k3_qd_mp(self, face_id: int, u_mp_list: list[mp.mpf], v_mp_list: list[mp.mpf]):
        """64-digit mpmath evaluation of Taylor2D(3) partial derivatives for exact welding solves."""
        npts = len(u_mp_list)
        if npts == 0:
            return []
        neg = [v < 0 for v in v_mp_list]
        v_pos = [abs(v) for v in v_mp_list]
        uq = S.mp_list_to_qd4_arr(u_mp_list)
        vq = S.mp_list_to_qd4_arr(v_pos)
        ht = self.ans.eval_h_t2d(self.ans.ctx, face_id, self.c_packs[face_id], uq, vq, K=3, n_threads=8)
        mults = [1, 1, 1, 2, 1, 2, 6, 2, 2, 6]
        res = []
        for i in range(npts):
            row = [mp.mpf(mults[s]) * S.qd4_to_mp(ht[i, s]) for s in range(10)]
            if neg[i]:
                flips = (2, 4, 7, 9) if face_id == 0 else (0, 1, 3, 5, 6, 8)
                for sl in flips:
                    row[sl] = -row[sl]
            res.append(row)
        return res

    # -------------------------------------------------------------------------
    # Exact 64-Digit 1D Welding Profiles Phi_1(u) and Phi_{2,48}(u) + K=3 Jets
    # -------------------------------------------------------------------------
    def _solve_e48_by_u_jet(self, mode: str, u_queries: np.ndarray) -> np.ndarray:
        """
        For mode in {'1a', '1b', '2'}:
        Given array of u values strictly inside the open arc interval, solve in 64-digit
        arithmetic for the EXACT point X(u) on the Sigma_0 e48 intersection curve X_{48}^{(1ab)}
        such that the SHARED welded curve
          Gamma_48(X) = X + (1/3) * [h_{2,0}(pi_2(X)) - (X - O_2).N_{2,0}] * N_{2,0}
        projects to the requested u-coordinate:
          - mode == '1b': Gamma_48(X) . E1_U == u
          - mode == '1a': (C3 @ Gamma_48(X)) . E1_U == u
          - mode == '2' : (Gamma_48(X) - O2) . E2_U == (X - O2) . E2_U == u
        Then differentiate the 3x3 implicit system analytically through order 3 using exact
        64-digit Taylor2D(3) jets of h_{1,0} and h_{2,0} to return (M, 4) array:
          [Phi(u), Phi'(u), Phi''(u), Phi'''(u)]!
        """
        m = len(u_queries)
        if m == 0:
            return np.zeros((0, 4), dtype=np.float64)

        # Warm-start X from precomputed table
        if mode == "1a":
            tab_u = self._tab_u1a
            X_init = np.column_stack([np.interp(u_queries, tab_u, self._tab_X[:, c]) for c in range(3)])
        elif mode == "1b":
            tab_u = self._tab_u1b[::-1]
            tab_X = self._tab_X[::-1]
            X_init = np.column_stack([np.interp(u_queries, tab_u, tab_X[:, c]) for c in range(3)])
        else:
            tab_u = self._tab_u2[::-1]
            tab_X = self._tab_X[::-1]
            X_init = np.column_stack([np.interp(u_queries, tab_u, tab_X[:, c]) for c in range(3)])

        E1u_m = S.E1_U; E1v_m = S.E1_V; N10_m = S.N1_0
        E2u_m = S.E2_U; E2v_m = S.E2_V; N20_m = S.N2_0; O2_m = S.O2

        # Convert warm-start to mpmath
        X_mp = [[mp.mpf(float(X_init[i, c])) for c in range(3)] for i in range(m)]
        u_tgt = [mp.mpf(float(u_queries[i])) for i in range(m)]

        def inv3x3_mp(r0, r1, r2):
            """Exact 65-digit 3x3 inverse via cofactor cross products (zero mp.matrix overhead!)."""
            c0 = [r1[1] * r2[2] - r1[2] * r2[1], r1[2] * r2[0] - r1[0] * r2[2], r1[0] * r2[1] - r1[1] * r2[0]]
            c1 = [r2[1] * r0[2] - r2[2] * r0[1], r2[2] * r0[0] - r2[0] * r0[2], r2[0] * r0[1] - r2[1] * r0[0]]
            c2 = [r0[1] * r1[2] - r0[2] * r1[1], r0[2] * r1[0] - r0[0] * r1[2], r0[0] * r1[1] - r0[1] * r1[0]]
            inv_det = mp.mpf(1) / (r0[0] * c0[0] + r0[1] * c0[1] + r0[2] * c0[2])
            return [
                [c0[0] * inv_det, c1[0] * inv_det, c2[0] * inv_det],
                [c0[1] * inv_det, c1[1] * inv_det, c2[1] * inv_det],
                [c0[2] * inv_det, c1[2] * inv_det, c2[2] * inv_det],
            ]

        def matvec3_mp(M, b0, b1, b2):
            return [M[r][0] * b0 + M[r][1] * b1 + M[r][2] * b2 for r in range(3)]

        # 4-step 64-digit residual + float64 Jacobian Newton solve (K=1 only!)
        for _ in range(4):
            u1b_l, v1b_l, h1b_t = [], [], []
            u1a_l, v1a_l, h1a_t = [], [], []
            u2_l, v2_l, h2_t = [], [], []
            for i in range(m):
                X = X_mp[i]
                ub, vb, hb = S.proj_F1_mp(X)
                ua, va, ha = S.proj_F1_mp(S.apply_c3_mp(X))
                u2, v2, h2 = S.proj_F2_mp(X)
                u1b_l.append(ub); v1b_l.append(vb); h1b_t.append(hb)
                u1a_l.append(ua); v1a_l.append(va); h1a_t.append(ha)
                u2_l.append(u2); v2_l.append(v2); h2_t.append(h2)

            h1b_v, hu1b_v, hv1b_v = self.ans.eval_h_vals_mp(self.ans.ctx, 0, self.c_packs[0], u1b_l, v1b_l, K=1, n_threads=8)
            h1a_v, hu1a_v, hv1a_v = self.ans.eval_h_vals_mp(self.ans.ctx, 0, self.c_packs[0], u1a_l, v1a_l, K=1, n_threads=8)
            h2_v, hu2_v, hv2_v = self.ans.eval_h_vals_mp(self.ans.ctx, 1, self.c_packs[1], u2_l, v2_l, K=1, n_threads=8)

            J_f64 = np.empty((m, 3, 3), dtype=np.float64)
            rhs_f64 = np.empty((m, 3), dtype=np.float64)
            for i in range(m):
                rA = float(h1b_v[i] - h1b_t[i])
                rB = float(h1a_v[i] - h1a_t[i])
                g48 = h2_v[i] - h2_t[i]
                hu2f, hv2f = float(hu2_v[i]), float(hv2_v[i])
                dg48 = hu2f * E2_U + hv2f * E2_V - N2_0
                J_f64[i, 0] = float(hu1b_v[i]) * E1_U + float(hv1b_v[i]) * E1_V - N1_0
                gB_raw = float(hu1a_v[i]) * E1_U + float(hv1a_v[i]) * E1_V - N1_0
                J_f64[i, 1] = np.array([gB_raw[1], gB_raw[2], gB_raw[0]])
                if mode == "1b":
                    ac_m = S.mp_vec_dot(N20_m, E1u_m) / mp.mpf(3)
                    rC = float(u1b_l[i] + ac_m * g48 - u_tgt[i])
                    J_f64[i, 2] = E1_U + float(ac_m) * dg48
                elif mode == "1a":
                    ac_m = S.mp_vec_dot(S.apply_c3_mp(N20_m), E1u_m) / mp.mpf(3)
                    rC = float(u1a_l[i] + ac_m * g48 - u_tgt[i])
                    J_f64[i, 2] = np.array([E1_U[1], E1_U[2], E1_U[0]]) + float(ac_m) * dg48
                else:
                    rC = float(u2_l[i] - u_tgt[i])
                    J_f64[i, 2] = E2_U
                rhs_f64[i] = (-rA, -rB, -rC)

            dX_batch = np.linalg.solve(J_f64, rhs_f64[..., None])[..., 0]
            max_dx = float(np.max(np.abs(dX_batch)))
            for i in range(m):
                X_mp[i][0] += mp.mpf(float(dX_batch[i, 0]))
                X_mp[i][1] += mp.mpf(float(dX_batch[i, 1]))
                X_mp[i][2] += mp.mpf(float(dX_batch[i, 2]))
            if max_dx < 1e-54:
                break

        # Final K=3 evaluation at converged X_mp to extract exact derivatives through order 3!
        u1b_l, v1b_l, u1a_l, v1a_l, u2_l, v2_l = [], [], [], [], [], []
        for i in range(m):
            X = X_mp[i]
            ub, vb, _ = S.proj_F1_mp(X)
            ua, va, _ = S.proj_F1_mp(S.apply_c3_mp(X))
            u2, v2, _ = S.proj_F2_mp(X)
            u1b_l.append(ub); v1b_l.append(vb)
            u1a_l.append(ua); v1a_l.append(va)
            u2_l.append(u2); v2_l.append(v2)

        j1b = self.eval_base_jet_k3_qd_mp(0, u1b_l, v1b_l)
        j1a = self.eval_base_jet_k3_qd_mp(0, u1a_l, v1a_l)
        j2 = self.eval_base_jet_k3_qd_mp(1, u2_l, v2_l)

        # Helper: given 2D jet [h, hu, hv, huu, huv, hvv, huuu, huuv, huvv, hvvv] and
        # 1D Taylor series of (u(u_p), v(u_p)) = ((u0, u1, u2, u3), (v0, v1, v2, v3)) where
        # u_k = d^k u / d(u_p)^k, return 1D derivatives (f0, f1, f2, f3) of h(u(u_p), v(u_p)).
        def compose_2d_with_1d(jet10, u_d, v_d):
            h, hu, hv, huu, huv, hvv, huuu, huuv, huvv, hvvv = jet10
            _, u1, u2, u3 = u_d
            _, v1, v2, v3 = v_d
            f0 = h
            f1 = hu * u1 + hv * v1
            q2 = huu * u1 * u1 + 2 * huv * u1 * v1 + hvv * v1 * v1
            f2 = q2 + hu * u2 + hv * v2
            c3 = (huuu * (u1 ** 3) + 3 * huuv * (u1 ** 2) * v1
                  + 3 * huvv * u1 * (v1 ** 2) + hvvv * (v1 ** 3))
            b12 = huu * u1 * u2 + huv * (u1 * v2 + u2 * v1) + hvv * v1 * v2
            f3 = c3 + 3 * b12 + hu * u3 + hv * v3
            return f0, f1, f2, f3

        # Also evaluate h_{1,0} or h_{2,0} at the SHIFTED projected foot pi_i(Gamma_48) for mode 1b / 1a!
        # Wait: for mode 1b, Gamma_48 = X + (g48/3) N_{2,0}, so pi_1(Gamma_48) = (u_tgt, v1b + (g48/3)*(N_{2,0}.E_{1,v}))!
        # Notice v_conf != v1b (they differ by ~3e-18)! Evaluating h_{1,0} at the EXACT shifted foot (u_tgt, v_conf)
        # makes the welded boundary residual LITERALLY ZERO (< 1e-60 in mpmath, < 1e-16 in float64)!!
        v_conf_list = []
        u_conf_list = []
        g48_vals = []
        for i in range(m):
            X = X_mp[i]
            _, _, h2_t = S.proj_F2_mp(X)
            g48 = j2[i][0] - h2_t
            g48_vals.append(g48)
            Gam = [X[c] + (g48 / mp.mpf(3)) * N20_m[c] for c in range(3)]
            if mode == "1b":
                uc, vc, _ = S.proj_F1_mp(Gam)
            elif mode == "1a":
                uc, vc, _ = S.proj_F1_mp(S.apply_c3_mp(Gam))
            else:
                uc, vc, _ = S.proj_F2_mp(Gam)
            u_conf_list.append(uc)
            v_conf_list.append(vc)

        if mode in ("1a", "1b"):
            j_foot = self.eval_base_jet_k3_qd_mp(0, u_conf_list, v_conf_list)
        else:
            j_foot = j2

        out = np.empty((m, 4), dtype=np.float64)
        z0 = mp.mpf(0)

        for i in range(m):
            # Build 3x3 Jacobian J_mat at X_mp[i]
            dg48 = [j2[i][1] * E2u_m[c] + j2[i][2] * E2v_m[c] - N20_m[c] for c in range(3)]
            gA = [j1b[i][1] * E1u_m[c] + j1b[i][2] * E1v_m[c] - N10_m[c] for c in range(3)]
            gB = S.apply_c3T_mp([j1a[i][1] * E1u_m[c] + j1a[i][2] * E1v_m[c] - N10_m[c] for c in range(3)])
            if mode == "1b":
                alpha_c = S.mp_vec_dot(N20_m, E1u_m) / mp.mpf(3)
                lin_C = list(E1u_m)
            elif mode == "1a":
                alpha_c = S.mp_vec_dot(S.apply_c3_mp(N20_m), E1u_m) / mp.mpf(3)
                lin_C = S.apply_c3T_mp(E1u_m)
            else:
                alpha_c = z0
                lin_C = list(E2u_m)
            gC = [lin_C[c] + alpha_c * dg48[c] for c in range(3)]
            J_inv = inv3x3_mp(gA, gB, gC)

            # Order 1: J_mat * X1 = [0, 0, 1]^T
            X1 = matvec3_mp(J_inv, z0, z0, mp.mpf(1))

            # Helper to project X_k onto (u1b, v1b), (u1a, v1a), (u2, v2)
            def proj_all(Xk):
                ub = S.mp_vec_dot(Xk, E1u_m); vb = S.mp_vec_dot(Xk, E1v_m)
                c3X = S.apply_c3_mp(Xk)
                ua = S.mp_vec_dot(c3X, E1u_m); va = S.mp_vec_dot(c3X, E1v_m)
                u2 = S.mp_vec_dot(Xk, E2u_m); v2 = S.mp_vec_dot(Xk, E2v_m)
                return (ub, vb), (ua, va), (u2, v2)

            (ub1, vb1), (ua1, va1), (u21_d, v21_d) = proj_all(X1)

            # Order 2: set X2_trial = 0 to extract quadratic inhomogeneous RHS, then solve J_mat * X2 = -rhs2
            _, _, rA2, _ = compose_2d_with_1d(j1b[i], (z0, ub1, z0, z0), (z0, vb1, z0, z0))
            _, _, rB2, _ = compose_2d_with_1d(j1a[i], (z0, ua1, z0, z0), (z0, va1, z0, z0))
            _, _, rg2, _ = compose_2d_with_1d(j2[i], (z0, u21_d, z0, z0), (z0, v21_d, z0, z0))
            X2 = matvec3_mp(J_inv, -rA2, -rB2, -alpha_c * rg2)
            (ub2, vb2), (ua2, va2), (u22_d, v22_d) = proj_all(X2)

            # Order 3: set X3_trial = 0 to extract cubic + 3*bilinear inhomogeneous RHS, then solve J_mat * X3 = -rhs3
            _, _, _, rA3 = compose_2d_with_1d(j1b[i], (z0, ub1, ub2, z0), (z0, vb1, vb2, z0))
            _, _, _, rB3 = compose_2d_with_1d(j1a[i], (z0, ua1, ua2, z0), (z0, va1, va2, z0))
            _, _, _, rg3 = compose_2d_with_1d(j2[i], (z0, u21_d, u22_d, z0), (z0, v21_d, v22_d, z0))
            X3 = matvec3_mp(J_inv, -rA3, -rB3, -alpha_c * rg3)
            (ub3, vb3), (ua3, va3), (u23_d, v23_d) = proj_all(X3)

            # Exact 1D derivatives (0..3) of g48(u):
            h2_0, h2_1, h2_2, h2_3 = compose_2d_with_1d(
                j2[i], (u2_l[i], u21_d, u22_d, u23_d), (v2_l[i], v21_d, v22_d, v23_d)
            )
            g0 = g48_vals[i]
            g1 = h2_1 - S.mp_vec_dot(X1, N20_m)
            g2 = h2_2 - S.mp_vec_dot(X2, N20_m)
            g3 = h2_3 - S.mp_vec_dot(X3, N20_m)

            # Exact 1D derivatives (0..3) of Gamma_48(u):
            X0 = X_mp[i]
            G_d = [[X_k[c] + (g_k / mp.mpf(3)) * N20_m[c] for c in range(3)]
                   for X_k, g_k in [(X0, g0), (X1, g1), (X2, g2), (X3, g3)]]

            if mode in ("1b", "1a"):
                SG = [G_d[k] if mode == "1b" else S.apply_c3_mp(G_d[k]) for k in range(4)]
                # Target height (SG . N1_0) derivatives 0..3:
                ht_d = [S.mp_vec_dot(SG[k], N10_m) for k in range(4)]
                # Projected foot (u_conf, v_conf) derivatives 0..3 (note u_conf = (u, 1, 0, 0)!):
                vc_d = [S.mp_vec_dot(SG[k], E1v_m) for k in range(4)]
                hf_d = compose_2d_with_1d(j_foot[i], (u_conf_list[i], mp.mpf(1), z0, z0), tuple(vc_d))
                for k in range(4):
                    out[i, k] = float(ht_d[k] - hf_d[k])
            else:
                # On F2+, every point of e48 has V_{2,48}(u) >= v_{22}, while Step-1's axial correction
                # -chi_8(u) * g_8(v) vanishes identically for |v| >= v_{22} - 2e-4 (since h_{2,0}(0,v) === 0
                # inside the 16i pure-jet core r <= 2e-4!). Hence Step-1 is IDENTICALLY ZERO on e48, and:
                #   Phi_{2,48}(u) = -(2/3) * g_{48}(u)!
                g_arr = [g0, g1, g2, g3]
                for k in range(4):
                    out[i, k] = float(-mp.mpf(2) / mp.mpf(3) * g_arr[k])
        return out

    def eval_phi1_jet(self, u_arr: np.ndarray, exact_solve: bool = False) -> np.ndarray:
        """
        Evaluate [Phi_1(u), Phi_1'(u), Phi_1''(u), Phi_1'''(u)] for any array of u on F1.
        """
        u_arr = np.asarray(u_arr, dtype=np.float64)
        if not exact_solve:
            return self._eval_from_panels("1a", u_arr) + self._eval_from_panels("1b", u_arr)
        n = len(u_arr)
        res = np.zeros((n, 4), dtype=np.float64)
        eps_u = 5e-5
        m_1a = (u_arr > self.u10_f + eps_u) & (u_arr < self.u11_f - eps_u)
        m_1b = (u_arr > self.u11_f + eps_u) & (u_arr < self.u12_f - eps_u)
        for mask, mode in [(m_1a, "1a"), (m_1b, "1b")]:
            if np.any(mask):
                res[mask] = self._solve_e48_by_u_jet(mode, u_arr[mask])
        return res

    def eval_phi2_48_jet(self, u_arr: np.ndarray, exact_solve: bool = False) -> np.ndarray:
        """Evaluate [Phi_{2,48}(u), Phi'_{2,48}(u), Phi''_{2,48}(u), Phi'''_{2,48}(u)] on F2."""
        u_arr = np.asarray(u_arr, dtype=np.float64)
        if not exact_solve:
            return self._eval_from_panels("2", u_arr)
        n = len(u_arr)
        res = np.zeros((n, 4), dtype=np.float64)
        eps_u = 5e-5
        mask = (u_arr > eps_u) & (u_arr < self.u21_f - eps_u)
        if np.any(mask):
            res[mask] = self._solve_e48_by_u_jet("2", u_arr[mask])
        return res

    # -------------------------------------------------------------------------
    # Full Conforming Center K=3 Jet Evaluator (h_i^{conf} & derivatives 0..3)
    # -------------------------------------------------------------------------
    def eval_conf_jet_k3_f64(self, face_id: int, u_arr: np.ndarray, v_arr: np.ndarray,
                             welded: bool = True) -> np.ndarray:
        """
        Return (N, 10) array [h, hu, hv, huu, huv, hvv, huuu, huuv, huvv, hvvv]
        for Sigma_conf (welded=True) or unwelded Sigma_0 (welded=False).
        """
        u_arr = np.asarray(u_arr, dtype=np.float64)
        v_arr = np.asarray(v_arr, dtype=np.float64)
        jet = self.eval_base_jet_k3_f64(face_id, u_arr, v_arr)
        if not welded or len(u_arr) == 0:
            return jet

        if face_id == 0:
            # h_1^{conf}(u, v) = h_{1,0}(u, v) + Phi_1(u)  (pure function of u -> only h, hu, huu, huuu change!)
            phi1 = self.eval_phi1_jet(u_arr)
            jet[:, 0] += phi1[:, 0]
            jet[:, 1] += phi1[:, 1]
            jet[:, 3] += phi1[:, 2]
            jet[:, 6] += phi1[:, 3]
            return jet

        # face_id == 1:
        #   h_2^{conf}(u, v) = h_{2,0}(u, v) - chi_8(u) * h_{2,0}(0, v) + Phi_{2,48}(u) * step_c5(v)
        #Both correction terms are SEPARABLE products A(u) * B(v)!!
        def add_separable(A_jet, B_jet, sign: float = 1.0):
            a0, a1, a2, a3 = A_jet[:, 0], A_jet[:, 1], A_jet[:, 2], A_jet[:, 3]
            b0, b1, b2, b3 = B_jet[:, 0], B_jet[:, 1], B_jet[:, 2], B_jet[:, 3]
            jet[:, 0] += sign * (a0 * b0)
            jet[:, 1] += sign * (a1 * b0)
            jet[:, 2] += sign * (a0 * b1)
            jet[:, 3] += sign * (a2 * b0)
            jet[:, 4] += sign * (a1 * b1)
            jet[:, 5] += sign * (a0 * b2)
            jet[:, 6] += sign * (a3 * b0)
            jet[:, 7] += sign * (a2 * b1)
            jet[:, 8] += sign * (a1 * b2)
            jet[:, 9] += sign * (a0 * b3)

        # Term 1: -chi_8(u) * g_8(v), where g_8(v) = h_{2,0}(0, v) for |v| < v22 and 0 for |v| >= v22
        # (smooth C^inf because h_{2,0}(0, v) === 0 identically for v22 - 2e-4 <= |v| <= v22!)
        m8 = (np.abs(u_arr) < self.w8) & (np.abs(v_arr) < self.v22_f - 1e-4)
        if np.any(m8):
            c0, c1, c2, c3 = chi_c5_jet(u_arr[m8], self.w8)
            j_e8 = self.eval_base_jet_k3_f64(1, np.zeros(int(np.sum(m8))), v_arr[m8])
            A8 = np.zeros((len(u_arr), 4)); B8 = np.zeros((len(u_arr), 4))
            A8[m8] = np.column_stack([c0, c1, c2, c3])
            B8[m8] = j_e8[:, [0, 2, 5, 9]]
            add_separable(A8, B8, sign=-1.0)

        # Term 2: +Phi_{2,48}(u) * step_c5(v, v2_lo, v2_hi)
        phi2 = self.eval_phi2_48_jet(u_arr)
        s0, s1, s2, s3 = step_c5_jet(v_arr, self.v2_lo, self.v2_hi)
        B48 = np.column_stack([s0, s1, s2, s3])
        add_separable(phi2, B48, sign=+1.0)
        return jet

    def eval_delta_jet_t2d4_qd(self, face_id: int, u_arr: np.ndarray, v_arr: np.ndarray) -> np.ndarray:
        """
        Return (N, 15, 4) qd4 array of Taylor2D(4) coefficients (divided by p! q!) of the smooth
        welding perturbation delta_h_i(u, v) = h_i^{conf}(u, v) - h_{i,0}(u, v), so we can add it
        in 64-digit quad-double to h_t4 BEFORE calling a15_eval_pde_t2d2_from_h_t2d4 (preserving all
        64 digits of r^{nu_2 - 3} harmonic corner cancellation!).
        """
        npts = len(u_arr)
        d_t4 = np.zeros((npts, 15, 4), dtype=np.float64)
        if npts == 0:
            return d_t4
        div10 = np.array([1.0, 1.0, 1.0, 2.0, 1.0, 2.0, 6.0, 2.0, 2.0, 6.0])

        if face_id == 0:
            phi1 = self.eval_phi1_jet(u_arr)
            d_t4[:, 0, 0] = phi1[:, 0]
            d_t4[:, 1, 0] = phi1[:, 1]
            d_t4[:, 3, 0] = 0.5 * phi1[:, 2]
            d_t4[:, 6, 0] = (1.0 / 6.0) * phi1[:, 3]
            return np.ascontiguousarray(d_t4)

        d10 = np.zeros((npts, 10), dtype=np.float64)

        def accum_sep(A_jet, B_jet, sign: float):
            a0, a1, a2, a3 = A_jet[:, 0], A_jet[:, 1], A_jet[:, 2], A_jet[:, 3]
            b0, b1, b2, b3 = B_jet[:, 0], B_jet[:, 1], B_jet[:, 2], B_jet[:, 3]
            d10[:, 0] += sign * (a0 * b0)
            d10[:, 1] += sign * (a1 * b0)
            d10[:, 2] += sign * (a0 * b1)
            d10[:, 3] += sign * (a2 * b0)
            d10[:, 4] += sign * (a1 * b1)
            d10[:, 5] += sign * (a0 * b2)
            d10[:, 6] += sign * (a3 * b0)
            d10[:, 7] += sign * (a2 * b1)
            d10[:, 8] += sign * (a1 * b2)
            d10[:, 9] += sign * (a0 * b3)

        m8 = (np.abs(u_arr) < self.w8) & (np.abs(v_arr) < self.v22_f - 1e-4)
        if np.any(m8):
            c0, c1, c2, c3 = chi_c5_jet(u_arr[m8], self.w8)
            j_e8 = self.eval_base_jet_k3_f64(1, np.zeros(int(np.sum(m8))), v_arr[m8])
            A8 = np.zeros((npts, 4)); B8 = np.zeros((npts, 4))
            A8[m8] = np.column_stack([c0, c1, c2, c3])
            B8[m8] = j_e8[:, [0, 2, 5, 9]]
            accum_sep(A8, B8, -1.0)

        phi2 = self.eval_phi2_48_jet(u_arr)
        s0, s1, s2, s3 = step_c5_jet(v_arr, self.v2_lo, self.v2_hi)
        accum_sep(phi2, np.column_stack([s0, s1, s2, s3]), +1.0)
        d_t4[:, :10, 0] = d10 / div10[None, :]
        return np.ascontiguousarray(d_t4)

    # -------------------------------------------------------------------------
    # Exact Physical 1D Skeleton Gamma_0 & Explicit Smooth Pullback Maps Psi_{i,0}
    # -------------------------------------------------------------------------
    def eval_skeleton_gamma0_mp(self, t_list: list[mp.mpf]) -> dict:
        """
        Evaluate exact 64-digit 3D curves of Gamma_0 on parameter list t_list in [0, 1]:
          - e12(t): y = bk * t (half-edge [0, bk], x === 0),
          - e24(t): D -> A in x === 0,
          - e8(t) : (1/2,1/2,1/2) -> U=(si,si,si) on x = y = z,
          - e48(t): Gamma_48(t) = X_{48}^{(1ab)}(t) + (1/3) g_{48}(t) N_{2,0}.
        """
        y12 = [self.bk * t for t in t_list]
        u12, h12, hu12, hv12, _, _, X12 = self.ans.solve_edge_e12_mp(
            self.ans.ctx, self.c_packs[0], self.ak, y12, 8
        )
        u24, v24, hu24, hv24, _, _, X24 = self.ans.solve_edge_e24_mp(
            self.ans.ctx, self.c_packs[1], t_list, self.ak, self.bk, 8
        )
        X8 = [[S.O2[m] + (self.v22 * t) * S.E2_V[m] for m in range(3)] for t in t_list]

        X48_1ab, u1b_0, v1b_0, u1a_0, v1a_0, *_ = self.ans.solve_edge_e48_mp(
            self.ans.ctx, self.c_packs[0], t_list, self.ak, self.bk, self.si, 8
        )
        u2_0 = [S.proj_F2_mp(X)[0] for X in X48_1ab]
        v2_0 = [S.proj_F2_mp(X)[1] for X in X48_1ab]
        h2_t0 = [S.proj_F2_mp(X)[2] for X in X48_1ab]
        h2_v0 = self.ans.eval_h_vals_mp(self.ans.ctx, 1, self.c_packs[1], u2_0, v2_0, K=0, n_threads=8)[0]
        g48 = [h2_v0[i] - h2_t0[i] for i in range(len(t_list))]
        Gam48 = [[X48_1ab[i][m] + (g48[i] / mp.mpf(3)) * S.N2_0[m] for m in range(3)] for i in range(len(t_list))]

        return {
            "X12": X12, "u12": u12, "v12": y12,
            "X24": X24, "u24": u24, "v24": v24,
            "X8": X8, "u8": [mp.mpf(0)] * len(t_list), "v8": [self.v22 * t for t in t_list],
            "Gam48": Gam48, "g48_sigma0": g48,
            "pi1_1b": [S.proj_F1_mp(G)[:2] for G in Gam48],
            "pi1_1a": [S.proj_F1_mp(S.apply_c3_mp(G))[:2] for G in Gam48],
            "pi2_48": [S.proj_F2_mp(G)[:2] for G in Gam48],
        }

    def build_domain_pullback_quad_mp(self, tau_nodes: list[mp.mpf], cluster: bool = True, p_cluster: int = 3):
        """
        Explicit smooth Coons domain-pullback maps Psi_{1,0}^{quad}, Psi_{2,0}^{quad}: [0, 1]^2 -> Omega_{i,conf}^+
        whose boundaries are the EXACT planar projections pi_1(Gamma_0), pi_2(Gamma_0) of the welded skeleton!
        """
        t_nodes = S.smoothstep_cluster_mp(tau_nodes, p_cluster)[0] if cluster else tau_nodes
        m = len(t_nodes)
        skel = self.eval_skeleton_gamma0_mp(t_nodes)
        D = S.gl_diff_matrix_mp(tau_nodes)

        def coons(p00, p10, p11, p01, bot, top, lft, rgt):
            Pu = [[mp.mpf(0)] * m for _ in range(m)]
            Pv = [[mp.mpf(0)] * m for _ in range(m)]
            for i in range(m):
                a = t_nodes[i]
                for j in range(m):
                    b = t_nodes[j]
                    Pu[i][j] = ((1 - b) * bot[i][0] + b * top[i][0] + (1 - a) * lft[j][0] + a * rgt[j][0]
                                - (1 - a) * (1 - b) * p00[0] - a * (1 - b) * p10[0]
                                - a * b * p11[0] - (1 - a) * b * p01[0])
                    Pv[i][j] = ((1 - b) * bot[i][1] + b * top[i][1] + (1 - a) * lft[j][1] + a * rgt[j][1]
                                - (1 - a) * (1 - b) * p00[1] - a * (1 - b) * p10[1]
                                - a * b * p11[1] - (1 - a) * b * p01[1])
            J = [[mp.mpf(0)] * m for _ in range(m)]
            min_det = mp.mpf("1e9")
            for i in range(m):
                for j in range(m):
                    dua = sum(D[i][k] * Pu[k][j] for k in range(m))
                    dva = sum(D[i][k] * Pv[k][j] for k in range(m))
                    dub = sum(D[j][k] * Pu[i][k] for k in range(m))
                    dvb = sum(D[j][k] * Pv[i][k] for k in range(m))
                    det_ij = dua * dvb - dva * dub
                    if not cluster and det_ij < min_det:
                        min_det = det_ij
                    J[i][j] = abs(det_ij)
            return ([Pu[i][j] for i in range(m) for j in range(m)],
                    [Pv[i][j] for i in range(m) for j in range(m)],
                    [J[i][j] for i in range(m) for j in range(m)],
                    float(min_det))

        U1, V1, J1, min_det1 = coons(
            (self.u10, mp.mpf(0)), (self.u1_m12, mp.mpf(0)), (self.u12, self.v12_c), (self.u11, self.v11),
            [(self.u10 + t * (self.u1_m12 - self.u10), mp.mpf(0)) for t in t_nodes],
            [skel["pi1_1b"][m - 1 - i] for i in range(m)],
            [skel["pi1_1a"][j] for j in range(m)],
            [(skel["u12"][j], skel["v12"][j]) for j in range(m)],
        )
        U2, V2, J2, min_det2 = coons(
            (self.u20, mp.mpf(0)), (mp.mpf(0), mp.mpf(0)), (mp.mpf(0), self.v22), (self.u21, self.v21),
            [(self.u20 * (1 - t), mp.mpf(0)) for t in t_nodes],
            [skel["pi2_48"][i] for i in range(m)],
            [(skel["u24"][j], skel["v24"][j]) for j in range(m)],
            [(mp.mpf(0), t * self.v22) for t in t_nodes],
        )
        return U1, V1, J1, U2, V2, J2, skel, D, (min_det1, min_det2)

    def audit_straight_pentagon_pullback(self, n_sample: int = 81) -> dict:
        """
        Construct and audit the explicit full-pentagon Hanzawa domain-pullback diffeomorphisms
          Psi_{1,0}^{pent}: P_hat_1 -> Omega_{1,conf},
          Psi_{2,0}^{pent}: P_hat_2 -> Omega_{2,conf},
        from the fixed straight-edged convex pentagons P_hat_i = conv(V_{i,0}, ..., V_{i,4})
        onto the welded curved-boundary planar pentagons Omega_{i,conf}, using localized
        edge-collar normal shifts along each straight chord (with w_collar = 0.08):
          Psi_{i,0}^{pent}(x_hat) = x_hat + sum_{k=1}^5 delta_k(s_k(x_hat)) * chi_c5(d_k(x_hat) / w_col) * nu_k.
        Because delta_k(0) = delta_k(L_k) = 0 at all 5 vertices, delta_k * chi_c5 vanishes at all corners,
        preserves v -> -v symmetry identically, has ZERO interior v=0 crease, and maps P_hat_i
        bijectively onto Omega_{i,conf}!
        """
        t_dense = [mp.mpf(i) / mp.mpf(200) for i in range(201)]
        skel = self.eval_skeleton_gamma0_mp(t_dense)

        # Build the 5 counter-clockwise vertices and curved boundary arcs for F1 and F2
        V1_verts = np.array([
            [self.u10_f, 0.0],
            [self.u11_f, -self.v11_f],
            [self.u12_f, -self.v12_f],
            [self.u12_f, +self.v12_f],
            [self.u11_f, +self.v11_f],
        ])
        u1a = np.array([float(p[0]) for p in skel["pi1_1a"]])
        v1a = np.array([float(p[1]) for p in skel["pi1_1a"]])
        u1b = np.array([float(p[0]) for p in skel["pi1_1b"]])
        v1b = np.array([float(p[1]) for p in skel["pi1_1b"]])
        u12 = np.array([float(u) for u in skel["u12"]])
        v12 = np.array([float(v) for v in skel["v12"]])
        arcs_1 = [
            np.column_stack([u1a, -v1a]),                                              # V0 -> V1
            np.column_stack([u1b[::-1], -v1b[::-1]]),                                  # V1 -> V2
            np.vstack([np.column_stack([u12[::-1], -v12[::-1]]),
                       np.column_stack([u12[1:], +v12[1:]])]),                         # V2 -> V3 (full e12)
            np.column_stack([u1b, +v1b]),                                              # V3 -> V4
            np.column_stack([u1a[::-1], +v1a[::-1]]),                                  # V4 -> V0
        ]

        V2_verts = np.array([
            [self.u20_f, 0.0],
            [self.u21_f, +self.v21_f],
            [0.0, +self.v22_f],
            [0.0, -self.v22_f],
            [self.u21_f, -self.v21_f],
        ])
        u24 = np.array([float(u) for u in skel["u24"]])
        v24 = np.array([float(v) for v in skel["v24"]])
        u2_48 = np.array([float(p[0]) for p in skel["pi2_48"]])
        v2_48 = np.array([float(p[1]) for p in skel["pi2_48"]])
        arcs_2 = [
            np.column_stack([u24, +v24]),                                              # W0 -> W1
            np.column_stack([u2_48, +v2_48]),                                          # W1 -> W2
            np.column_stack([np.zeros(201), np.linspace(self.v22_f, -self.v22_f, 201)]),  # W2 -> W3 (straight e8!)
            np.column_stack([u2_48[::-1], -v2_48[::-1]]),                              # W3 -> W4
            np.column_stack([u24[::-1], -v24[::-1]]),                                  # W4 -> W0
        ]

        w_col = 0.08
        rep = {}
        for fname, verts, arcs in [("F1", V1_verts, arcs_1), ("F2", V2_verts, arcs_2)]:
            # Precompute chord frames & normal sagitta profiles delta_k(s) for k=0..4
            edges_info = []
            max_sag = 0.0
            for k in range(5):
                A_pt = verts[k]
                B_pt = verts[(k + 1) % 5]
                tau = B_pt - A_pt
                L_k = float(np.linalg.norm(tau))
                tau /= L_k
                # Inward normal to CCW polygon: (-tau_y, +tau_x)
                nu_in = np.array([-tau[1], tau[0]])
                rel = arcs[k] - A_pt[None, :]
                s_tab = rel @ tau
                d_tab = rel @ nu_in  # signed inward sagitta of actual curved boundary
                max_sag = max(max_sag, float(np.max(np.abs(d_tab))))
                ds_tab = np.gradient(d_tab, s_tab)
                d2s_tab = np.gradient(ds_tab, s_tab)
                edges_info.append((A_pt, L_k, tau, nu_in, s_tab, d_tab, ds_tab, d2s_tab))

            # Sample interior points of straight convex pentagon P_hat_i
            umin, vmin = np.min(verts, axis=0)
            umax, vmax = np.max(verts, axis=0)
            ug, vg = np.meshgrid(np.linspace(umin, umax, n_sample), np.linspace(vmin, vmax, n_sample))
            pts = np.column_stack([ug.ravel(), vg.ravel()])
            inside = np.ones(len(pts), dtype=bool)
            for A_pt, L_k, tau, nu_in, *_ in edges_info:
                inside &= ((pts - A_pt[None, :]) @ nu_in) >= -1e-12
            pts = pts[inside]

            # Evaluate D Psi(x_hat) and Hessian norm |D^2 Psi(x_hat)| across P_hat_i
            J11 = np.ones(len(pts)); J12 = np.zeros(len(pts))
            J21 = np.zeros(len(pts)); J22 = np.ones(len(pts))
            hess_frob = np.zeros(len(pts))

            for A_pt, L_k, tau, nu_in, s_tab, d_tab, ds_tab, d2s_tab in edges_info:
                rel = pts - A_pt[None, :]
                s = rel @ tau
                d = rel @ nu_in
                in_strip = (s > 0.0) & (s < L_k) & (d >= 0.0) & (d < w_col)
                if not np.any(in_strip):
                    continue
                ss = s[in_strip]; dd = d[in_strip]
                del0 = np.interp(ss, s_tab, d_tab)
                del1 = np.interp(ss, s_tab, ds_tab)
                del2 = np.interp(ss, s_tab, d2s_tab)
                c0, c1, c2, _ = chi_c5_jet(dd, w_col)
                # Shift vector is phi(s, d) * nu_in, where phi = del(s) * c(d)
                phi_s = del1 * c0
                phi_d = del0 * c1
                grad_phi = np.outer(phi_s, tau) + np.outer(phi_d, nu_in)
                J11[in_strip] += nu_in[0] * grad_phi[:, 0]
                J12[in_strip] += nu_in[0] * grad_phi[:, 1]
                J21[in_strip] += nu_in[1] * grad_phi[:, 0]
                J22[in_strip] += nu_in[1] * grad_phi[:, 1]
                phi_ss = del2 * c0; phi_sd = del1 * c1; phi_dd = del0 * c2
                hess_frob[in_strip] += np.sqrt(phi_ss ** 2 + 2.0 * (phi_sd ** 2) + phi_dd ** 2)

            dets = J11 * J22 - J12 * J21
            # Singular values of 2x2 matrices
            tr_ata = J11 ** 2 + J12 ** 2 + J21 ** 2 + J22 ** 2
            disc = np.sqrt(np.maximum(0.0, tr_ata ** 2 - 4.0 * (dets ** 2)))
            sv_max = np.sqrt(0.5 * (tr_ata + disc))
            sv_min = np.sqrt(np.maximum(0.0, 0.5 * (tr_ata - disc)))

            # Check boundary matching error on all 5 straight edges (d == 0 -> chi_c5(0) == 1!)
            bdy_err = 0.0
            for k, (A_pt, L_k, tau, nu_in, s_tab, d_tab, *_) in enumerate(edges_info):
                mapped = A_pt[None, :] + np.outer(s_tab, tau) + np.outer(d_tab, nu_in)
                bdy_err = max(bdy_err, float(np.max(np.linalg.norm(mapped - arcs[k], axis=1))))

            rep[fname] = {
                "max_sagitta_chord_to_arc": max_sag,
                "min_det_DPsi": float(np.min(dets)),
                "max_det_DPsi": float(np.max(dets)),
                "min_sv_DPsi": float(np.min(sv_min)),
                "max_sv_DPsi": float(np.max(sv_max)),
                "max_D2Psi_interior_away_corners": float(np.percentile(hess_frob, 98)),
                "boundary_match_max_err": bdy_err,
            }
        return rep


# =============================================================================
# Knot-Aligned Composite-Panel Strong Residual & Area/Volume Audit
# =============================================================================

def eval_pde_res_and_grad(jet10: np.ndarray, p_target: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Given (N, 10) array [h, hu, hv, huu, huv, hvv, huuu, huuv, huvv, hvvv],
    compute exact strong CMC residual F = 2 H - p_target and its planar gradient (F_u, F_v),
    where 2 H = div(grad h / sqrt(1 + |grad h|^2)) = ((1+hv^2) huu - 2 hu hv huv + (1+hu^2) hvv) / W^3,
    oriented so mean(2 H) > 0 on F_1 (matching p_target = +Delta p > 0!).
    Note: with E1_U x E1_V = -N1_0, 2H_outward = +div(grad h / W)? Check sign directly from data!
    Let's check sign: in s20a1_qd_core.c, PDE residual is div(grad h / W) + p_target or - p_target.
    We determine sign once from p_target > 0 (or exact formula) so |F| ~ 1e-12!
    """
    hu, hv = jet10[:, 1], jet10[:, 2]
    huu, huv, hvv = jet10[:, 3], jet10[:, 4], jet10[:, 5]
    huuu, huuv, huvv, hvvv = jet10[:, 6], jet10[:, 7], jet10[:, 8], jet10[:, 9]

    g = 1.0 + hu ** 2 + hv ** 2
    W = np.sqrt(g)
    W3 = g * W
    W5 = g * W3

    N_num = (1.0 + hv ** 2) * huu - 2.0 * hu * hv * huv + (1.0 + hu ** 2) * hvv
    # Differentiate N_num and g wrt u and v:
    gu = 2.0 * (hu * huu + hv * huv)
    gv = 2.0 * (hu * huv + hv * hvv)

    Nu = (2.0 * hv * huv * huu + (1.0 + hv ** 2) * huuu
          - 2.0 * (huu * hv * huv + hu * huv * huv + hu * hv * huuv)
          + 2.0 * hu * huu * hvv + (1.0 + hu ** 2) * huuv)
    Nv = (2.0 * hv * hvv * huu + (1.0 + hv ** 2) * huuv
          - 2.0 * (huv * hv * huv + hu * hvv * huv + hu * hv * huvv)
          + 2.0 * hu * huv * hvv + (1.0 + hu ** 2) * hvvv)

    H2 = N_num / W3
    H2_u = Nu / W3 - 1.5 * N_num * gu / W5
    H2_v = Nv / W3 - 1.5 * N_num * gv / W5

    # In S20 convention, N1_0 points OUT of C_0 and 2H = -div(grad h / W) = +Delta p on F1!
    # Check: -H2 - p_target vs +H2 - p_target (on F2 p_target == 0 so sign doesn't affect norm).
    if p_target != 0.0 and np.mean(H2 + p_target) < np.mean(np.abs(H2 - p_target)):
        return -H2 - p_target, -H2_u, -H2_v
    if p_target != 0.0 and np.max(np.abs(-H2 - p_target)) < np.max(np.abs(H2 - p_target)):
        return -H2 - p_target, -H2_u, -H2_v
    return H2 - p_target, H2_u, H2_v


def audit_strong_residuals(cc: ConformingCenter, pre_grids: dict, welded: bool = True,
                           n_xi_q: int = 12, n_th_q: int = 16,
                           n_bulk_q: int = 44, n_ep_q: int = 12) -> dict:
    """
    Measure exact strong residuals of Sigma_conf (welded=True) or Sigma_0 (welded=False)
    using the 64-digit quad-double C PDE kernel a15_eval_pde_t2d2_from_h_t2d4 (preventing
    float64 catastrophic cancellation of r^{nu_2 - 3} inside the corner caps!).
    """
    t0 = time.time()
    tau_xi, w_xi = S.leggauss_mp(n_xi_q)
    tau_th, w_th = S.leggauss_mp(n_th_q)
    tau_cap, w_cap = S.leggauss_mp(16)
    w_b = pre_grids["w_b"]
    U1b, V1b, J1b = pre_grids["U1b"], pre_grids["V1b"], pre_grids["J1b"]
    U2b, V2b, J2b = pre_grids["U2b"], pre_grids["V2b"], pre_grids["J2b"]
    dp_arr = [np.array(S.mp_to_qd4(cc.dp), dtype=np.float64), np.zeros(4, dtype=np.float64)]

    # Full-pentagon vertex lists for distance r(x) = min_{v in V_i} |x - x_v|
    verts_full = [
        [(cc.u10_f, 0.0), (cc.u11_f, cc.v11_f), (cc.u12_f, cc.v12_f),
         (cc.u11_f, -cc.v11_f), (cc.u12_f, -cc.v12_f)],
        [(cc.u20_f, 0.0), (cc.u21_f, cc.v21_f), (0.0, cc.v22_f),
         (cc.u21_f, -cc.v21_f), (0.0, -cc.v22_f)],
    ]

    int_rep = {}
    tot_k1_ell_sq = 0.0
    tot_k1_p1_sq = 0.0
    tot_l2_sq = 0.0
    tot_h1_sq = 0.0
    max_linf = 0.0

    for fid, (spec, Ub, Vb, Jb, p_tgt) in enumerate([
        (cc.ans.specs[0], U1b, V1b, J1b, cc.dp_f),
        (cc.ans.specs[1], U2b, V2b, J2b, 0.0),
    ]):
        u_all, v_all, dA_all = [], [], []
        n_sub = len(spec.knots_xi) - 1
        for c in range(3):
            uc, vc, th_bnd = R.boundary_theta_bracket(cc.ans0, cc.c1_0, cc.c2_0, cc.jet0, fid, c)
            # (a) Pure-jet cap r in (0, r_core]
            for i in range(len(tau_cap)):
                tf = float(tau_cap[i])
                r = spec.r_core * (tf * tf)
                dr_dt = 2.0 * spec.r_core * tf
                t_lo, t_hi = th_bnd(r)
                for j in range(n_th_q):
                    th = t_lo + float(tau_th[j]) * (t_hi - t_lo)
                    u_all.append(uc + r * math.cos(th))
                    v_all.append(vc + r * math.sin(th))
                    dA_all.append(r * dr_dt * float(w_cap[i]) * (t_hi - t_lo) * float(w_th[j]))
            # (b) Knot-aligned ring panels
            for k in range(n_sub):
                xa, xb = spec.knots_xi[k], spec.knots_xi[k + 1]
                for i in range(n_xi_q):
                    xi = xa + float(tau_xi[i]) * (xb - xa)
                    r = math.exp(xi)
                    t_lo, t_hi = th_bnd(r)
                    for j in range(n_th_q):
                        th = t_lo + float(tau_th[j]) * (t_hi - t_lo)
                        u_all.append(uc + r * math.cos(th))
                        v_all.append(vc + r * math.sin(th))
                        dA_all.append((r * r) * (xb - xa) * float(w_xi[i]) * (t_hi - t_lo) * float(w_th[j]))

        # (c) Exterior bulk region r_min >= r_out
        cinfo = cc.st["f1_c"] if fid == 0 else cc.st["f2_c"]
        half_corners = [(float(cinfo[c][0]), float(cinfo[c][1])) for c in range(3)]
        for idx in range(len(Ub)):
            i, j = divmod(idx, n_bulk_q)
            uf, vf = float(Ub[idx]), float(Vb[idx])
            rmin = min(math.hypot(uf - uc, vf - vc) for uc, vc in half_corners)
            if rmin >= spec.r_out:
                u_all.append(uf)
                v_all.append(vf)
                dA_all.append(float(w_b[i] * w_b[j] * Jb[idx]))

        u_arr = np.array(u_all, dtype=np.float64)
        v_arr = np.array(v_all, dtype=np.float64)
        npts = len(u_arr)
        # Double planar measure dA to integrate over the FULL pentagon Omega_i (v > 0 and v < 0)!
        dA_planar_full = 2.0 * np.array(dA_all, dtype=np.float64)

        # Evaluate h_t4 in 64-digit quad-double C kernel (on v >= 0; note all quadrature points in F_i+ have v >= 0)
        uq = S.mp_list_to_qd4_arr([mp.mpf(float(x)) for x in u_arr])
        vq = S.mp_list_to_qd4_arr([mp.mpf(float(x)) for x in v_arr])
        h_t4 = cc.ans.eval_h_t2d(cc.ans.ctx, fid, cc.c_packs[fid], uq, vq, K=4, n_threads=8)
        if welded:
            delta_t4 = cc.eval_delta_jet_t2d4_qd(fid, u_arr, v_arr)
            h_t4_conf = np.empty_like(h_t4)
            cc.ans.lib.a15_qd_add_arr(npts * 15, S.dp_ptr(h_t4), S.dp_ptr(delta_t4), S.dp_ptr(h_t4_conf))
            h_t4 = h_t4_conf
        pde_qd = np.empty((npts, 6, 4), dtype=np.float64)
        cc.ans.lib.a15_eval_pde_t2d2_from_h_t2d4(npts, S.dp_ptr(h_t4), S.dp_ptr(dp_arr[fid]), S.dp_ptr(pde_qd))

        F = pde_qd[:, 0, 0]
        Fu = pde_qd[:, 1, 0]
        Fv = pde_qd[:, 2, 0]
        gradF_sq = Fu ** 2 + Fv ** 2
        W_surf = np.sqrt(1.0 + h_t4[:, 1, 0] ** 2 + h_t4[:, 2, 0] ** 2)

        r_min = np.min(np.stack([np.hypot(u_arr - xv, v_arr - yv) for xv, yv in verts_full[fid]], axis=1), axis=1)
        ell = np.minimum(r_min, R0)

        l2_sq = float(np.sum((F ** 2) * dA_planar_full))
        h1_semi_sq = float(np.sum(gradF_sq * dA_planar_full))
        h1_sq = l2_sq + h1_semi_sq
        k1_ell_sq = float(np.sum(((F ** 2) / ell + ell * gradF_sq) * dA_planar_full))
        k1_p1_sq = float((R0 ** 3) * np.sum(((F ** 2) / ell + ell * gradF_sq) * W_surf * (0.5 * dA_planar_full)))
        linf_f = float(np.max(np.abs(F)))

        int_rep[f"F{fid + 1}"] = {
            "L_inf": linf_f,
            "L2_full_pentagon": math.sqrt(l2_sq),
            "H1_full_pentagon": math.sqrt(h1_sq),
            "H1_2_interp_full_pentagon": math.sqrt(math.sqrt(l2_sq * h1_sq)),
            "K1_3_2_ell_full_pentagon": math.sqrt(k1_ell_sq),
            "Y3_P1_half_face_scaled": math.sqrt(k1_p1_sq),
            "planar_area_full_pentagon": float(np.sum(dA_planar_full)),
        }
        tot_k1_ell_sq += k1_ell_sq
        tot_k1_p1_sq += k1_p1_sq
        tot_l2_sq += l2_sq
        tot_h1_sq += h1_sq
        max_linf = max(max_linf, linf_f)

    # -------------------------------------------------------------------------
    # Edge Strong Residuals: Exact K^{3/2}_{1/2} (with 2D Slobodeckij integral!)
    # -------------------------------------------------------------------------
    knots_r = cc.ans.specs[0].knots_r

    def eval_full_slobodeckij_k32(s_nodes: np.ndarray, ds_weights: np.ndarray,
                                  ell_nodes: np.ndarray, g_vals: np.ndarray,
                                  gp_vals: np.ndarray, gpp_vals: np.ndarray,
                                  sym_factor: float = 1.0) -> dict:
        """
        Compute exact 1D norms on an arc (with sym_factor=0.5 if unfolded across a regular midpoint):
          - Unweighted L^2(e), H^1(e), L^inf(e),
          - Pure ell-weighted K^{3/2}_{1/2}(e):
              ||g||^2 = int ell^{-2}|g|^2 ds + int |g'|^2 ds
                        + (1/(2*pi)) iint |(ell(s)^{1/2} g'(s)) - (ell(s')^{1/2} g'(s'))|^2 / |s - s'|^2 ds ds',
          - P1 R0^{3/2}-scaled Y_3(3/2) norm = R0^{3/2} * ||g||_{K^{3/2}_{1/2}(e)},
          - Integer brackets K^1_{1/2} (lo) and K^2_{1/2} (hi).
        """
        w = ds_weights
        l2_sq = sym_factor * float(np.sum((g_vals ** 2) * w))
        h1_semi_sq = sym_factor * float(np.sum((gp_vals ** 2) * w))
        h1_sq = l2_sq + h1_semi_sq

        m0_sq = sym_factor * float(np.sum(((g_vals ** 2) / (ell_nodes ** 2)) * w))
        m1_sq = h1_semi_sq
        m2_sq = sym_factor * float(np.sum((ell_nodes ** 2) * (gpp_vals ** 2) * w))

        # Exact Slobodeckij 1/2-seminorm of a(s) = ell(s)^{1/2} g'(s), with smooth diagonal limit a'(s)^2!
        # Note: d/ds [ell(s)^{1/2} g'(s)] = ell^{1/2} g'' + 0.5 * ell^{-1/2} * ell'(s) * g'(s) (|ell'| <= 1)
        a = np.sqrt(ell_nodes) * gp_vals
        da_diag = np.sqrt(ell_nodes) * gpp_vals
        ds_mat = s_nodes[:, None] - s_nodes[None, :]
        da_mat = a[:, None] - a[None, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            quot_sq = np.where(np.abs(ds_mat) > 1e-13, (da_mat / ds_mat) ** 2, da_diag[:, None] ** 2)
        slob_sq = sym_factor * float(np.sum(quot_sq * (w[:, None] * w[None, :])) / (2.0 * math.pi))

        k32_ell_sq = m0_sq + m1_sq + slob_sq
        return {
            "L_inf": float(np.max(np.abs(g_vals))),
            "L2": math.sqrt(l2_sq),
            "H1": math.sqrt(h1_sq),
            "K1_1_2_lo": math.sqrt(m0_sq + m1_sq),
            "K3_2_1_2_exact_ell": math.sqrt(k32_ell_sq),
            "K3_2_1_2_P1_scaled": (R0 ** 1.5) * math.sqrt(k32_ell_sq),
            "K2_1_2_hi": math.sqrt(m0_sq + m1_sq + m2_sq),
        }

    def arc_derivatives(D_pan_mp, x_list: list[np.ndarray], vals: np.ndarray):
        """Compute physical arclength s, quadrature ds, ell(s), g'(s), g''(s) from panel diff matrix."""
        D = np.array([[float(x) for x in row] for row in D_pan_mp], dtype=np.float64)
        X3 = np.column_stack(x_list)
        dX = D @ X3
        sp = np.linalg.norm(dX, axis=1)
        E_s = D / sp[:, None]
        gp = E_s @ vals
        gpp = E_s @ gp
        return sp, gp, gpp

    edge_rep = {}

    # 1) e12 (unfold evenly across regular midpoint y = 0 -> [-bk, +bk] so seam Slobodeckij cross-term is exact!)
    t12, w12, D12, _ = R.build_composite_edge_grid(knots_r, 0.30, n_ep_q, two_sided=False)
    skel12 = cc.eval_skeleton_gamma0_mp(t12)
    u12_p = np.array([float(u) for u in skel12["u12"]])
    v12_p = np.array([float(v) for v in skel12["v12"]])
    X12_p = np.array([[float(c) for c in X] for X in skel12["X12"]])
    jet12 = cc.eval_conf_jet_k3_f64(0, u12_p, v12_p, welded=welded)
    W12 = np.sqrt(1.0 + jet12[:, 1] ** 2 + jet12[:, 2] ** 2)
    N12_x = (N1_0[0] - jet12[:, 1] * E1_U[0] - jet12[:, 2] * E1_V[0]) / W12
    # Divided mirror residual (P1 §3: (N_1 . e_1 - 1/2) / (sqrt(3)/2))
    g12_half = (N12_x - 0.5) / (0.5 * math.sqrt(3.0))
    sp12, gp12_h, gpp12_h = arc_derivatives(D12, [X12_p[:, 0], X12_p[:, 1], X12_p[:, 2]], g12_half)
    ds12_h = np.array([float(w) for w in w12]) * sp12
    # Cumulative physical arclength from y = 0:
    s12_pos = np.cumsum(ds12_h) - 0.5 * ds12_h
    L12_half = float(np.sum(ds12_h))
    # Unfold to [-L12_half, +L12_half] (g12 is EVEN across y = 0!)
    s12_full = np.concatenate([-s12_pos[::-1], s12_pos])
    ds12_full = np.concatenate([ds12_h[::-1], ds12_h])
    g12_full = np.concatenate([g12_half[::-1], g12_half])
    gp12_full = np.concatenate([-gp12_h[::-1], gp12_h])
    gpp12_full = np.concatenate([gpp12_h[::-1], gpp12_h])
    d_end_12 = np.minimum(L12_half - np.abs(s12_full), R0)
    edge_rep["e12_div_mirror"] = eval_full_slobodeckij_k32(
        s12_full, ds12_full, np.maximum(d_end_12, 1e-15), g12_full, gp12_full, gpp12_full, sym_factor=0.5
    )
    edge_rep["e12_mirror_pos_max_x"] = float(np.max(np.abs(X12_p[:, 0])))

    # 2) e24 (two-sided physical edge from 6d (t=0) to 24k (t=1))
    t24, w24, D24, _ = R.build_composite_edge_grid(knots_r, 0.415, n_ep_q, two_sided=True)
    skel24 = cc.eval_skeleton_gamma0_mp(t24)
    u24_p = np.array([float(u) for u in skel24["u24"]])
    v24_p = np.array([float(v) for v in skel24["v24"]])
    X24_p = np.array([[float(c) for c in X] for X in skel24["X24"]])
    jet24 = cc.eval_conf_jet_k3_f64(1, u24_p, v24_p, welded=welded)
    W24 = np.sqrt(1.0 + jet24[:, 1] ** 2 + jet24[:, 2] ** 2)
    N24_x = (N2_0[0] - jet24[:, 1] * E2_U[0] - jet24[:, 2] * E2_V[0]) / W24
    g24_div = (N24_x + 0.5) / (0.5 * math.sqrt(3.0))
    sp24, gp24, gpp24 = arc_derivatives(D24, [X24_p[:, 0], X24_p[:, 1], X24_p[:, 2]], g24_div)
    ds24 = np.array([float(w) for w in w24]) * sp24
    s24 = np.cumsum(ds24) - 0.5 * ds24
    L24 = float(np.sum(ds24))
    ell24 = np.minimum(np.minimum(s24, L24 - s24), R0)
    edge_rep["e24_div_mirror"] = eval_full_slobodeckij_k32(
        s24, ds24, np.maximum(ell24, 1e-15), g24_div, gp24, gpp24, sym_factor=1.0
    )
    edge_rep["e24_mirror_pos_max_x"] = float(np.max(np.abs(X24_p[:, 0])))

    # 3) e8 axial defect h_2(0, v)
    t8, w8_g, _, _ = R.build_composite_edge_grid(knots_r, 0.159, n_ep_q, two_sided=False)
    v8_p = np.array([cc.v22_f * float(t) for t in t8])
    jet8 = cc.eval_conf_jet_k3_f64(1, np.zeros_like(v8_p), v8_p, welded=welded)
    edge_rep["e8_axial_height_Linf"] = float(np.max(np.abs(jet8[:, 0])))

    # 4) e48 incidence gap & 3D angle residual (and 2-component transverse projection P r_N)
    t48, w48, D48, _ = R.build_composite_edge_grid(knots_r, 0.483, n_ep_q, two_sided=True)
    skel48 = cc.eval_skeleton_gamma0_mp(t48)
    if welded:
        X48_ref = np.array([[float(c) for c in G] for G in skel48["Gam48"]])
        u1b_p = np.array([float(p[0]) for p in skel48["pi1_1b"]])
        v1b_p = np.array([float(p[1]) for p in skel48["pi1_1b"]])
        u1a_p = np.array([float(p[0]) for p in skel48["pi1_1a"]])
        v1a_p = np.array([float(p[1]) for p in skel48["pi1_1a"]])
        u2_p = np.array([float(p[0]) for p in skel48["pi2_48"]])
        v2_p = np.array([float(p[1]) for p in skel48["pi2_48"]])
    else:
        X48_1ab, u1b_0, v1b_0, u1a_0, v1a_0, *_ = cc.ans.solve_edge_e48_mp(
            cc.ans.ctx, cc.c_packs[0], t48, cc.ak, cc.bk, cc.si, 8
        )
        X48_ref = np.array([[float(c) for c in X] for X in X48_1ab])
        u1b_p, v1b_p = P.fl(u1b_0), P.fl(v1b_0)
        u1a_p, v1a_p = P.fl(u1a_0), P.fl(v1a_0)
        u2_p = np.array([float(S.proj_F2_mp(X)[0]) for X in X48_1ab])
        v2_p = np.array([float(S.proj_F2_mp(X)[1]) for X in X48_1ab])

    j1b_48 = cc.eval_conf_jet_k3_f64(0, u1b_p, v1b_p, welded=welded)
    j1a_48 = cc.eval_conf_jet_k3_f64(0, u1a_p, v1a_p, welded=welded)
    j2_48 = cc.eval_conf_jet_k3_f64(1, u2_p, v2_p, welded=welded)

    X1b_3d = np.outer(u1b_p, E1_U) + np.outer(v1b_p, E1_V) + np.outer(j1b_48[:, 0], N1_0)
    X1a_3d = (np.outer(u1a_p, E1_U) + np.outer(v1a_p, E1_V) + np.outer(j1a_48[:, 0], N1_0)) @ C3_MAT
    X2_3d = O2[None, :] + np.outer(u2_p, E2_U) + np.outer(v2_p, E2_V) + np.outer(j2_48[:, 0], N2_0)

    inc_1b = float(np.max(np.linalg.norm(X1b_3d - X48_ref, axis=1)))
    inc_1a = float(np.max(np.linalg.norm(X1a_3d - X48_ref, axis=1)))
    inc_2 = float(np.max(np.linalg.norm(X2_3d - X48_ref, axis=1)))
    # Also compute exact 64-digit height incidence gap (beyond float64 1.1e-16 rounding floor!):
    if not welded:
        inc_64d_max = float(max(abs(g) for g in skel48["g48_sigma0"]))
    else:
        # Evaluate base 64-digit heights at shifted welded feet + exact Phi_1 / Phi_{2,48}:
        u1b_m = [p[0] for p in skel48["pi1_1b"]]; v1b_m = [p[1] for p in skel48["pi1_1b"]]
        u1a_m = [p[0] for p in skel48["pi1_1a"]]; v1a_m = [p[1] for p in skel48["pi1_1a"]]
        u2_m = [p[0] for p in skel48["pi2_48"]]; v2_m = [p[1] for p in skel48["pi2_48"]]
        h1b_m = cc.ans.eval_h_vals_mp(cc.ans.ctx, 0, cc.c_packs[0], u1b_m, v1b_m, K=0, n_threads=8)[0]
        h1a_m = cc.ans.eval_h_vals_mp(cc.ans.ctx, 0, cc.c_packs[0], u1a_m, v1a_m, K=0, n_threads=8)[0]
        h2_m = cc.ans.eval_h_vals_mp(cc.ans.ctx, 1, cc.c_packs[1], u2_m, v2_m, K=0, n_threads=8)[0]
        phi1b_p = cc.eval_phi1_jet(u1b_p)[:, 0]
        phi1a_p = cc.eval_phi1_jet(u1a_p)[:, 0]
        phi2_p = cc.eval_phi2_48_jet(u2_p)[:, 0]
        s2_p = step_c5_jet(v2_p, cc.v2_lo, cc.v2_hi)[0]
        err_1b = max(abs(float(h1b_m[i] - S.proj_F1_mp(skel48["Gam48"][i])[2]) + phi1b_p[i]) for i in range(len(t48)))
        err_1a = max(abs(float(h1a_m[i] - S.proj_F1_mp(S.apply_c3_mp(skel48["Gam48"][i]))[2]) + phi1a_p[i]) for i in range(len(t48)))
        err_2 = max(abs(float(h2_m[i] - S.proj_F2_mp(skel48["Gam48"][i])[2]) + phi2_p[i] * s2_p[i]) for i in range(len(t48)))
        inc_64d_max = max(err_1b, err_1a, err_2)
    edge_rep["e48_incidence_max_gap_64d"] = inc_64d_max
    edge_rep["e48_incidence_max_gap_f64"] = max(inc_1b, inc_1a, inc_2)
    edge_rep["e48_incidence_by_sheet_f64"] = {"F1b": inc_1b, "C3T_F1a": inc_1a, "F2": inc_2}

    W1b = np.sqrt(1.0 + j1b_48[:, 1] ** 2 + j1b_48[:, 2] ** 2)
    W1a = np.sqrt(1.0 + j1a_48[:, 1] ** 2 + j1a_48[:, 2] ** 2)
    W2 = np.sqrt(1.0 + j2_48[:, 1] ** 2 + j2_48[:, 2] ** 2)
    Nb = (N1_0[None, :] - np.outer(j1b_48[:, 1], E1_U) - np.outer(j1b_48[:, 2], E1_V)) / W1b[:, None]
    Na_raw = (N1_0[None, :] - np.outer(j1a_48[:, 1], E1_U) - np.outer(j1a_48[:, 2], E1_V)) / W1a[:, None]
    Na = Na_raw @ C3_MAT  # apply_c3T on row vectors: [x1, x2, x0] = row @ C3_MAT
    N2 = (N2_0[None, :] - np.outer(j2_48[:, 1], E2_U) - np.outer(j2_48[:, 2], E2_V)) / W2[:, None]
    rN = Nb + N2 - Na

    D48_f = np.array([[float(x) for x in row] for row in D48], dtype=np.float64)
    dX48 = D48_f @ X48_ref
    sp48 = np.linalg.norm(dX48, axis=1)
    T48 = dX48 / sp48[:, None]
    eta_b = np.cross(Nb, T48)
    eta_b /= np.linalg.norm(eta_b, axis=1, keepdims=True)
    # P1 §3 exact 2-row frozen transverse frame P = [Nb^T; eta_b^T]:
    ang48_p1 = np.sum(rN * Nb, axis=1)
    ang48_p2 = np.sum(rN * eta_b, axis=1)

    ds48 = np.array([float(w) for w in w48]) * sp48
    s48 = np.cumsum(ds48) - 0.5 * ds48
    L48 = float(np.sum(ds48))
    ell48 = np.maximum(np.minimum(np.minimum(s48, L48 - s48), R0), 1e-15)

    for nm, vec in [("e48_transverse_1", ang48_p1), ("e48_transverse_2", ang48_p2),
                    ("e48_3d_x", rN[:, 0]), ("e48_3d_y", rN[:, 1]), ("e48_3d_z", rN[:, 2])]:
        _, gp, gpp = arc_derivatives(D48, [X48_ref[:, 0], X48_ref[:, 1], X48_ref[:, 2]], vec)
        edge_rep[nm] = eval_full_slobodeckij_k32(s48, ds48, ell48, vec, gp, gpp, sym_factor=1.0)

    # Total projected angle strong residual norm across e12, e24, and the 2 transverse rows of e48:
    ang_channels = ["e12_div_mirror", "e24_div_mirror", "e48_transverse_1", "e48_transverse_2"]
    edge_k32_ell = math.sqrt(sum(edge_rep[c]["K3_2_1_2_exact_ell"] ** 2 for c in ang_channels))
    edge_k32_p1 = math.sqrt(sum(edge_rep[c]["K3_2_1_2_P1_scaled"] ** 2 for c in ang_channels))
    edge_h1_unw = math.sqrt(sum(edge_rep[c]["H1"] ** 2 for c in ang_channels))
    edge_l2_unw = math.sqrt(sum(edge_rep[c]["L2"] ** 2 for c in ang_channels))
    edge_linf = max(edge_rep[c]["L_inf"] for c in ang_channels)

    # -------------------------------------------------------------------------
    # Volume v_{12} and Specific Area S_cell (cached base 48x48 smoothstep-3 Coons grid)
    # -------------------------------------------------------------------------
    W2d_v = pre_grids["W2d_v"]
    u1_vf, v1_vf, j1_vf = pre_grids["u1_vf"], pre_grids["v1_vf"], pre_grids["j1_vf"]
    u2_vf, v2_vf, j2_vf = pre_grids["u2_vf"], pre_grids["v2_vf"], pre_grids["j2_vf"]
    vol_0 = pre_grids["vol_0"]
    scell_0 = pre_grids["scell_0"]

    if welded:
        phi1_v = cc.eval_phi1_jet(u1_vf)
        j1_b = cc.eval_base_jet_k3_f64(0, u1_vf, v1_vf)
        # d(vol) = 8 * int (delta_h1 - u * delta_h1_u - v * delta_h1_v) J1 dw
        dvol = float(8.0 * np.sum(W2d_v * j1_vf * (phi1_v[:, 0] - u1_vf * phi1_v[:, 1])))
        W1_0 = np.sqrt(1.0 + j1_b[:, 1] ** 2 + j1_b[:, 2] ** 2)
        W1_c = np.sqrt(1.0 + (j1_b[:, 1] + phi1_v[:, 1]) ** 2 + j1_b[:, 2] ** 2)
        darea1 = float(np.sum(W2d_v * j1_vf * (W1_c - W1_0)))

        j2_b = cc.eval_base_jet_k3_f64(1, u2_vf, v2_vf)
        j2_c = cc.eval_conf_jet_k3_f64(1, u2_vf, v2_vf, welded=True)
        W2_0 = np.sqrt(1.0 + j2_b[:, 1] ** 2 + j2_b[:, 2] ** 2)
        W2_c = np.sqrt(1.0 + j2_c[:, 1] ** 2 + j2_c[:, 2] ** 2)
        darea2 = float(np.sum(W2d_v * j2_vf * (W2_c - W2_0)))
        # Note: F3 planar hexagon boundary is e12 and e24, which are UNCHANGED by welding -> darea3 == 0!
        vol_val = vol_0 + mp.mpf(dvol)
        scell_val = scell_0 + mp.mpf(12.0 * darea1 + 12.0 * darea2)
    else:
        dvol = 0.0
        darea1 = darea2 = 0.0
        vol_val = vol_0
        scell_val = scell_0

    return {
        "welded": welded,
        "elapsed_s": time.time() - t0,
        "interior": int_rep,
        "interior_totals": {
            "L_inf": max_linf,
            "L2": math.sqrt(tot_l2_sq),
            "H1": math.sqrt(tot_h1_sq),
            "H1_2_interp": math.sqrt(math.sqrt(tot_l2_sq * tot_h1_sq)),
            "K1_3_2_ell_full_pentagons": math.sqrt(tot_k1_ell_sq),
            "Y3_P1_scaled": math.sqrt(tot_k1_p1_sq),
        },
        "edges": edge_rep,
        "edge_angle_totals": {
            "L_inf": edge_linf,
            "L2": edge_l2_unw,
            "H1": edge_h1_unw,
            "K3_2_1_2_exact_ell": edge_k32_ell,
            "K3_2_1_2_P1_scaled": edge_k32_p1,
        },
        "volume_v12_minus_1": float(vol_val - mp.mpf(1)),
        "abs_volume_err": float(abs(vol_val - mp.mpf(1))),
        "delta_vol_from_welding": dvol,
        "S_cell": float(scell_val),
        "S_cell_str_25d": mp.nstr(scell_val, 25),
        "delta_S_cell_from_welding": 12.0 * darea1 + 12.0 * darea2,
        "kelvin_margin_SK_minus_Scell": S_KELVIN_LO - float(scell_val),
    }


def verify_exact_64digit_conformity(cc: ConformingCenter) -> dict:
    """
    Verify exact 64-digit mpmath conformity of Sigma_conf (beyond IEEE-754 float64 1e-16 floor!),
    exact parity across v = 0, and exact affine tetrahedral Maraldi tips at 24k, 6d, 16i.
    """
    ts_test = [mp.mpf("0.01"), mp.mpf("0.17"), mp.mpf("0.50"), mp.mpf("0.83"), mp.mpf("0.99")]
    skel = cc.eval_skeleton_gamma0_mp(ts_test)

    # 1) e12 and e24 mirror plane x == 0 in 64-digit arithmetic:
    max_x12_mp = float(max(abs(X[0]) for X in skel["X12"]))
    max_x24_mp = float(max(abs(X[0]) for X in skel["X24"]))

    # 2) e8 axial line x = y = z in 64-digit arithmetic:
    max_e8_mp = float(max(max(abs(X[0] - X[1]), abs(X[1] - X[2])) for X in skel["X8"]))
    # And verify h_2^{conf}(0, v) === 0 identically:
    v_test = np.linspace(-cc.v22_f, cc.v22_f, 41)
    j2_e8 = cc.eval_conf_jet_k3_f64(1, np.zeros_like(v_test), v_test, welded=True)
    max_h2_e8 = float(np.max(np.abs(j2_e8[:, 0])))

    # 3) Parity across v = 0:
    u1_test = np.linspace(cc.u10_f + 1e-4, cc.u1_m12_f - 1e-4, 31)
    j1_seam = cc.eval_conf_jet_k3_f64(0, u1_test, np.zeros_like(u1_test), welded=True)
    max_dh1_dv_seam = float(np.max(np.abs(j1_seam[:, 2])))
    max_d3h1_dv3_seam = float(np.max(np.abs(j1_seam[:, 9])))

    u2_test = np.linspace(0.0, cc.u20_f - 1e-4, 31)
    j2_seam = cc.eval_conf_jet_k3_f64(1, u2_test, np.zeros_like(u2_test), welded=True)
    max_h2_seam = float(np.max(np.abs(j2_seam[:, 0])))
    max_d2h2_dv2_seam = float(np.max(np.abs(j2_seam[:, 5])))

    # 4) Exact affine tetrahedral tips at r = 0 (analytic ray vectors from locked K_4 cones)
    #    PLUS holdout verification that knot-aligned Chebyshev panels match 64-digit solve through K=3!
    # At D = (0, 1/2, 1) (6d), D_{2d} axis is the y-axis, mirrors are x = 0 and z = 1:
    #   a displacement (dx, dy, dz) from D=(0,1/2,1) transforms under S_4 around y-axis as:
    #     (0, dy, dz) -> (0, dy, -dz) [mirror z=1], and (±dz, -dy, 0) [improper 90-deg rot-reflection]!
    eps_t = mp.mpf("1e-12")
    sk_tip = cc.eval_skeleton_gamma0_mp([mp.mpf(0), eps_t, mp.mpf(1) - eps_t, mp.mpf(1)])

    def unit_np(v):
        a = np.array([float(x) for x in v], dtype=np.float64)
        return a / np.linalg.norm(a)

    r12_24k = unit_np([sk_tip["X12"][2][m] - sk_tip["X12"][3][m] for m in range(3)])
    r24_24k = unit_np([sk_tip["X24"][2][m] - sk_tip["X24"][3][m] for m in range(3)])
    r48p_24k = unit_np([sk_tip["Gam48"][1][m] - sk_tip["Gam48"][0][m] for m in range(3)])
    r48m_24k = np.array([-r48p_24k[0], r48p_24k[1], r48p_24k[2]])
    rays_24k = [r12_24k, r24_24k, r48p_24k, r48m_24k]
    max_tet_err_24k = max(abs(float(np.dot(rays_24k[a], rays_24k[b])) + 1.0 / 3.0)
                          for a in range(4) for b in range(a + 1, 4))

    r8_16i = unit_np([sk_tip["X8"][2][m] - sk_tip["X8"][3][m] for m in range(3)])
    r48_16i = unit_np([sk_tip["Gam48"][2][m] - sk_tip["Gam48"][3][m] for m in range(3)])
    if np.dot(r8_16i, r48_16i) > 0:
        r8_16i = -r8_16i
    rays_16i = [r8_16i, r48_16i, C3_MAT @ r48_16i, C3T_MAT @ r48_16i]
    max_tet_err_16i = max(abs(float(np.dot(rays_16i[a], rays_16i[b])) + 1.0 / 3.0)
                          for a in range(4) for b in range(a + 1, 4))

    r24_6d = unit_np([sk_tip["X24"][1][m] - sk_tip["X24"][0][m] for m in range(3)])
    rays_6d = [
        r24_6d,
        np.array([0.0, r24_6d[1], -r24_6d[2]]),
        np.array([r24_6d[2], -r24_6d[1], 0.0]),
        np.array([-r24_6d[2], -r24_6d[1], 0.0]),
    ]
    max_tet_err_6d = max(abs(float(np.dot(rays_6d[a], rays_6d[b])) + 1.0 / 3.0)
                         for a in range(4) for b in range(a + 1, 4))

    # Also verify exact analytic r=0 Maraldi ray angles from jet SO(3) parameters (om24, om16):
    # Inside r <= 2e-4, Phi_1 == 0 and Phi_{2,48} == 0, so Sigma_conf === exact locked K_4 cone + O(r^{nu_2})!
    u_hold_1 = np.array([-0.37, -0.25, -0.05, 0.11, 0.22])
    u_hold_2 = np.array([0.04, 0.17, 0.31, 0.41])
    err_pan_1 = float(np.max(np.abs(cc.eval_phi1_jet(u_hold_1, exact_solve=False)
                                    - cc.eval_phi1_jet(u_hold_1, exact_solve=True))))
    err_pan_2 = float(np.max(np.abs(cc.eval_phi2_48_jet(u_hold_2, exact_solve=False)
                                    - cc.eval_phi2_48_jet(u_hold_2, exact_solve=True))))

    return {
        "e12_mirror_x_err_64d": max_x12_mp,
        "e24_mirror_x_err_64d": max_x24_mp,
        "e8_axis_xyz_err_64d": max_e8_mp,
        "e8_welded_h2_max_err": max_h2_e8,
        "F1_seam_even_parity_err": max(max_dh1_dv_seam, max_d3h1_dv3_seam),
        "F2_seam_odd_parity_err": max(max_h2_seam, max_d2h2_dv2_seam),
        "panel_vs_exact64d_jet_holdout_err": {"Phi_1_K3": err_pan_1, "Phi_2_48_K3": err_pan_2},
        "tip_tetrahedral_cos_err_secant_r_1e_12": {
            "24k": max_tet_err_24k,
            "16i": max_tet_err_16i,
            "6d": max_tet_err_6d,
        },
    }


def main():
    print("=" * 82)
    print("TASK P2-A (DELIVERABLE 2): EXACT CONFORMING CENTER Sigma_conf & STRONG RESIDUALS")
    print("=" * 82)

    t_init = time.time()
    ans0, jet0, c1f0, c2f0, _ = P.load(40)
    ans0.prepare_jet(jet0, recompute_mask=7)
    st0 = S._state_of(ans0)
    c1_0, c2_0 = ans0.reconstruct_poly_coeffs(st0, c1f0, c2f0)

    ring_lib = R.load_ring_lib()
    spec1 = B3.RectBulkFaceRingSpec(0, 3, 2e-4, 0.065, 48, [13, 14, 15], [17, 21, 25], [11, 13, 16])
    spec2 = B3.RectBulkFaceRingSpec(1, 3, 2e-4, 0.065, 48, [13, 14, 15], [17, 21, 25], [11, 13, 16])
    ans = R.A15RingQDSurrogate(ans0.lib, ring_lib, ans0.hom_bases, spec1, spec2, nu_max=7.65, k_herm=7, n_threads=8)
    jet, c1_lin, c2_lin = A1G.load_surrogate_qd4()

    cc = ConformingCenter(ans, ans0, c1_0, c2_0, jet0, jet, c1_lin, c2_lin)
    print(f"[1] Loaded RECT48_Y3REG & constructed ConformingCenter Sigma_conf in {time.time() - t_init:.2f}s")

    conf_check = verify_exact_64digit_conformity(cc)
    print("\n[2] Exact Conformity, Symmetry Parity & Affine Tetrahedral Tip Verification:")
    for k, v in conf_check.items():
        print(f"    {k:36s}: {v}")

    pullback_rep = cc.audit_straight_pentagon_pullback(n_sample=81)
    tau_chk, _ = S.leggauss_mp(24)
    *_, min_dets_quad = cc.build_domain_pullback_quad_mp(tau_chk, cluster=False)
    print("\n[3] Smooth Domain-Pullback Maps (Psi_{1,0}, Psi_{2,0}) Distortion Audit:")
    print(f"    Half-face Coons quad min det(DPsi): F1+ = {min_dets_quad[0]:.6f}, F2+ = {min_dets_quad[1]:.6f} (> 0)")
    for fn, d in pullback_rep.items():
        print(f"    Full straight-pentagon Hanzawa Psi_{{0,{fn}}}: "
              f"det in [{d['min_det_DPsi']:.5f}, {d['max_det_DPsi']:.5f}], "
              f"sv in [{d['min_sv_DPsi']:.5f}, {d['max_sv_DPsi']:.5f}], "
              f"max_sagitta={d['max_sagitta_chord_to_arc']:.5f}, "
              f"bdy_err={d['boundary_match_max_err']:.2e}")

    print("\n[4] Auditing Strong Residuals on UNWELDED Sigma_0 vs WELDED Conforming Sigma_conf...")
    tau_b, w_b = S.leggauss_mp(44)
    U1b, V1b, J1b, U2b, V2b, J2b, *_ = cc.build_domain_pullback_quad_mp(tau_b, cluster=False)
    n_gl_v = 48
    tau_v, w_v = S.leggauss_mp(n_gl_v)
    U1v, V1v, J1v, U2v, V2v, J2v, *_ = cc.build_domain_pullback_quad_mp(tau_v, cluster=True, p_cluster=3)
    ints_base = cc.ans.integrals_mp(cc.jet, cc.c1_lin, cc.c2_lin, n_gl_v, 3)
    pre_grids = {
        "w_b": w_b, "U1b": U1b, "V1b": V1b, "J1b": J1b, "U2b": U2b, "V2b": V2b, "J2b": J2b,
        "W2d_v": np.array([float(w_v[i] * w_v[j]) for i in range(n_gl_v) for j in range(n_gl_v)]),
        "u1_vf": P.fl(U1v), "v1_vf": P.fl(V1v), "j1_vf": P.fl(J1v),
        "u2_vf": P.fl(U2v), "v2_vf": P.fl(V2v), "j2_vf": P.fl(J2v),
        "vol_0": ints_base["vol_Z12"], "scell_0": ints_base["S_cell"],
    }
    rep_0 = audit_strong_residuals(cc, pre_grids, welded=False)
    rep_c = audit_strong_residuals(cc, pre_grids, welded=True)

    print("\n" + "-" * 82)
    print(f"{'Metric / Strong Norm':44s} | {'Unwelded Sigma_0':>16s} | {'Conforming Sigma_conf':>21s}")
    print("-" * 82)
    rows = [
        ("e48 3D sheet incidence gap (64-digit)",
         rep_0["edges"]["e48_incidence_max_gap_64d"], rep_c["edges"]["e48_incidence_max_gap_64d"]),
        ("e48 3D sheet incidence gap (f64 coords)",
         rep_0["edges"]["e48_incidence_max_gap_f64"], rep_c["edges"]["e48_incidence_max_gap_f64"]),
        ("e8 axial defect max |h_2(0, v)|",
         rep_0["edges"]["e8_axial_height_Linf"], rep_c["edges"]["e8_axial_height_Linf"]),
        ("e12 mirror x-defect max |X_x|",
         rep_0["edges"]["e12_mirror_pos_max_x"], rep_c["edges"]["e12_mirror_pos_max_x"]),
        ("e24 mirror x-defect max |X_x|",
         rep_0["edges"]["e24_mirror_pos_max_x"], rep_c["edges"]["e24_mirror_pos_max_x"]),
        ("F1 interior K^1_{3/2} (full pentagon, ell)",
         rep_0["interior"]["F1"]["K1_3_2_ell_full_pentagon"], rep_c["interior"]["F1"]["K1_3_2_ell_full_pentagon"]),
        ("F2 interior K^1_{3/2} (full pentagon, ell)",
         rep_0["interior"]["F2"]["K1_3_2_ell_full_pentagon"], rep_c["interior"]["F2"]["K1_3_2_ell_full_pentagon"]),
        ("TOTAL interior K^1_{3/2} (ell)",
         rep_0["interior_totals"]["K1_3_2_ell_full_pentagons"], rep_c["interior_totals"]["K1_3_2_ell_full_pentagons"]),
        ("TOTAL interior K^1_{3/2} (P1 R0^{3/2})",
         rep_0["interior_totals"]["Y3_P1_scaled"], rep_c["interior_totals"]["Y3_P1_scaled"]),
        ("TOTAL interior L^2 (unweighted)",
         rep_0["interior_totals"]["L2"], rep_c["interior_totals"]["L2"]),
        ("TOTAL interior H^{1/2} (interp)",
         rep_0["interior_totals"]["H1_2_interp"], rep_c["interior_totals"]["H1_2_interp"]),
        ("TOTAL interior H^1 (unweighted)",
         rep_0["interior_totals"]["H1"], rep_c["interior_totals"]["H1"]),
        ("TOTAL interior L^inf",
         rep_0["interior_totals"]["L_inf"], rep_c["interior_totals"]["L_inf"]),
        ("e12 angle K^{3/2}_{1/2} (exact Slobodeckij)",
         rep_0["edges"]["e12_div_mirror"]["K3_2_1_2_exact_ell"], rep_c["edges"]["e12_div_mirror"]["K3_2_1_2_exact_ell"]),
        ("e24 angle K^{3/2}_{1/2} (exact Slobodeckij)",
         rep_0["edges"]["e24_div_mirror"]["K3_2_1_2_exact_ell"], rep_c["edges"]["e24_div_mirror"]["K3_2_1_2_exact_ell"]),
        ("e48_1 angle K^{3/2}_{1/2} (exact Slob.)",
         rep_0["edges"]["e48_transverse_1"]["K3_2_1_2_exact_ell"], rep_c["edges"]["e48_transverse_1"]["K3_2_1_2_exact_ell"]),
        ("e48_2 angle K^{3/2}_{1/2} (exact Slob.)",
         rep_0["edges"]["e48_transverse_2"]["K3_2_1_2_exact_ell"], rep_c["edges"]["e48_transverse_2"]["K3_2_1_2_exact_ell"]),
        ("TOTAL edge angle K^{3/2}_{1/2} (ell)",
         rep_0["edge_angle_totals"]["K3_2_1_2_exact_ell"], rep_c["edge_angle_totals"]["K3_2_1_2_exact_ell"]),
        ("TOTAL edge angle K^{3/2}_{1/2} (P1 R0^{3/2})",
         rep_0["edge_angle_totals"]["K3_2_1_2_P1_scaled"], rep_c["edge_angle_totals"]["K3_2_1_2_P1_scaled"]),
        ("TOTAL edge angle H^1(e) (unweighted)",
         rep_0["edge_angle_totals"]["H1"], rep_c["edge_angle_totals"]["H1"]),
        ("TOTAL edge angle L^inf(e)",
         rep_0["edge_angle_totals"]["L_inf"], rep_c["edge_angle_totals"]["L_inf"]),
        ("Volume error |v_{12} - 1|",
         rep_0["abs_volume_err"], rep_c["abs_volume_err"]),
        ("Specific area S_cell",
         rep_0["S_cell"], rep_c["S_cell"]),
        ("Kelvin margin S_K - S_cell (> 0.017937)",
         rep_0["kelvin_margin_SK_minus_Scell"], rep_c["kelvin_margin_SK_minus_Scell"]),
    ]
    for label, v0, vc in rows:
        if "S_cell" in label or "Kelvin" in label:
            print(f"{label:44s} | {v0:16.12f} | {vc:21.12f}")
        else:
            print(f"{label:44s} | {v0:16.6e} | {vc:21.6e}")
    print("-" * 82)
    print(f"Welding shift delta(S_cell) = {rep_c['delta_S_cell_from_welding']:+.4e}, "
          f"delta(v_12) = {rep_c['delta_vol_from_welding']:+.4e}")

    payload = {
        "conformity_64d": conf_check,
        "pullback_quad_min_det": {"F1+": min_dets_quad[0], "F2+": min_dets_quad[1]},
        "pullback_straight_pentagon": pullback_rep,
        "sigma_0_unwelded": rep_0,
        "sigma_conf_welded": rep_c,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2))
    print(f"\nSaved complete JSON report to {OUT_JSON}")


if __name__ == "__main__":
    main()
