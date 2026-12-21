#!/usr/bin/env python3
"""
Generate all 4 publication-grade figures for Project Kelvin -- Paper 3 (v2.0.0)
strictly from the frozen mathematical baseline commit 13c6db9 (research_v2/
certificates and paper3_v2/generated/ssot_constants_v2.json).

Outputs (vector PDF embedded in paper3_v2/main.tex + 300-DPI PNG previews)
in paper3_v2/figures/:
  1. fig1_wp_geometry_and_coons_atlas.{pdf,png}
  2. fig2_goal_a_nk_closure_and_kelvin.{pdf,png}
  3. fig3_goal_b_sectors_and_robin.{pdf,png}
  4. fig4_proof_dag_and_goal_c_gates.{pdf,png}

Strict purity and determinism:
  - Pure ASCII source file.
  - Zero dependence on v1.0.0 C99 evaluators or S21/S22/S23 certificates.
  - Geometry evaluated directly from the pinned v2.0.0 224-bit Arb welded center.
  - Deterministic PDF metadata (CreationDate=None) and fixed SOURCE_DATE_EPOCH.
"""
from __future__ import annotations

from collections import defaultdict
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
os.environ["SOURCE_DATE_EPOCH"] = "1797600000"
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_paper3_v2_cache")

ROOT = Path(__file__).resolve().parents[2]
CERT_A = ROOT / "research_v2" / "cert"
CERT_B = ROOT / "research_v2" / "goal_b"
CERT_C = ROOT / "research_v2" / "goal_c"
JOIN_JSON = ROOT / "research_v2" / "all_goals_abc_cert.json"
SSOT_JSON = ROOT / "paper3_v2" / "generated" / "ssot_constants_v2.json"
OUT_DIR = ROOT / "paper3_v2" / "figures"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
from matplotlib.collections import LineCollection
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np

OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif", "Computer Modern Roman"],
    "mathtext.fontset": "cm",
    "font.size": 9.8,
    "axes.titlesize": 10.6,
    "axes.labelsize": 9.8,
    "xtick.labelsize": 8.9,
    "ytick.labelsize": 8.9,
    "legend.fontsize": 8.8,
    "axes.linewidth": 0.85,
    "grid.linewidth": 0.45,
    "grid.alpha": 0.30,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Colorblind-safe scientific palette
C_F1 = "#2b6cb0"      # rich blue (F1 curved Z12-Z14 pentagons)
C_F2 = "#1b9e77"      # teal green (F2 curved Z14-Z14 minimal pentagons)
C_F3 = "#d99b16"      # warm gold (F3 planar Z14-Z14 hexagons)
C_RED = "#c0392b"     # crimson (negative / alert / threshold)
C_ORANGE = "#d95f02"  # burnt orange (outer Hardy disks / highlights)
C_PURPLE = "#6a51a3"  # muted violet (Goal C gates)
C_NAVY = "#1d3557"    # deep navy (text / headings)
C_DARK = "#1f2428"    # charcoal
C_GRAY = "#5c6670"    # secondary slate
C_LIGHT = "#f4f6f8"   # soft panel tint


def fmt_sci_floor(val: Decimal, sig: int = 3) -> str:
    """Format positive Decimal in scientific notation rounded strictly DOWN (<= val)."""
    assert val > 0
    exp = val.adjusted()
    mant = val.scaleb(-exp)
    q = Decimal(10) ** (-(sig - 1))
    floored = mant.quantize(q, rounding=ROUND_FLOOR)
    assert floored.scaleb(exp) <= val
    return f"{floored}e{exp:+03d}"


def save_fig(fig: plt.Figure, stem: str) -> None:
    pdf_path = OUT_DIR / f"{stem}.pdf"
    png_path = OUT_DIR / f"{stem}.png"
    fig.savefig(
        pdf_path,
        format="pdf",
        bbox_inches="tight",
        pad_inches=0.06,
        metadata={"CreationDate": None, "Producer": "Matplotlib", "Creator": "Matplotlib"},
    )
    fig.savefig(
        png_path,
        format="png",
        bbox_inches="tight",
        pad_inches=0.06,
        dpi=300,
        metadata={"Software": "Matplotlib"},
    )
    plt.close(fig)
    print(f"[OK] Saved {pdf_path.name} and {png_path.name}")


# ---------------------------------------------------------------------------
# Direct v2.0.0 224-bit Arb welded geometry evaluator (zero v1 C99 dependence)
# ---------------------------------------------------------------------------

CELL_CENTERS = np.array([
    [0.0, 0.0, 0.0],
    [1.0, 1.0, 1.0],
    [0.5, 0.0, 1.0],
    [1.5, 0.0, 1.0],
    [1.0, 0.5, 0.0],
    [1.0, 1.5, 0.0],
    [0.0, 1.0, 0.5],
    [0.0, 1.0, 1.5],
], dtype=np.float64)


def mod2_key(pt: np.ndarray, scale: float = 1e4) -> tuple[int, int, int]:
    q = np.mod(pt, 2.0)
    vals = np.round(q * scale).astype(np.int64) % int(round(2.0 * scale))
    return (int(vals[0]), int(vals[1]), int(vals[2]))


CELL_KEY_MAP = {mod2_key(CELL_CENTERS[i], 1e4): i for i in range(8)}


def build_group_oh_48() -> list[tuple[np.ndarray, np.ndarray]]:
    """48 torus symmetry actions of Pm-3n (signed permutations + odd shift (1,1,1))."""
    import itertools
    ops = []
    for perm in itertools.permutations((0, 1, 2)):
        inv_cnt = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
        odd = inv_cnt % 2 == 1
        t = np.array([1.0, 1.0, 1.0]) if odd else np.zeros(3)
        for signs in itertools.product((-1.0, 1.0), repeat=3):
            R = np.zeros((3, 3), dtype=np.float64)
            for row, (col, sgn) in enumerate(zip(perm, signs)):
                R[row, col] = sgn
            ops.append((R, t))
    assert len(ops) == 48
    return ops


def evaluate_v2_welded_geometry(n_grid: int = 11) -> dict:
    """
    Evaluate the exact v2.0.0 welded boundary curves (e12, e24, e48, e8) and
    the three fundamental Coons patches (F1+, F2+, F3_q) directly using
    research_v2/cert/c1_curves_and_traces.py and goal_b/verify_goal_b_coercivity.py.
    """
    sys.path[:0] = [str(CERT_B), str(CERT_A)]
    import verify_goal_b_coercivity as gb

    args = gb.center()
    gb.init(args)
    g = gb.g
    g.deg(12)

    def fmid(x) -> float:
        return float(x.mid())

    def eval_height(face_id: int, u_val: float, v_val: float) -> float:
        g.deg(1)
        u_j = g.J([g.R(u_val)])
        v_j = g.J([g.R(v_val)])
        reg = g.select(face_id, u_j, v_j)
        res, _ = g.graph(face_id, u_j, v_j, reg, {})
        return fmid(res[0][0])

    def eval_curve_3d_point(k: str, t_val: float) -> list[float]:
        """Exact point evaluation via pinned c1_curves_and_traces.predict at deg(1)."""
        if t_val <= 1e-12:
            pt = g.plane(k, g.tip(k, 0))
            return [fmid(c) for c in pt]
        if t_val >= 1.0 - 1e-12:
            pt = g.plane(k, g.tip(k, 1))
            return [fmid(c) for c in pt]

        c_arb = g.R(t_val)
        X, _, _ = g.predict(k, c_arb, g.Z, 1)
        pt = g.plane(k, g.raw(k, g.J([c_arb]), X))
        x_vec = [c[0] for c in pt]
        if k == "48":
            # Apply the exact P4-C transverse shift Gamma = X + (g/3) N2_0
            u2, v2, h2 = g.proj("2", x_vec)
            h2_val = eval_height(1, fmid(u2), fmid(v2))
            gap = g.R(h2_val) - h2
            n2 = g.frames["2"][2]
            x_vec = g.add(x_vec, g.mul(gap / 3, n2))
        return [fmid(c) for c in x_vec]

    def sample_curve(k: str, ts: np.ndarray) -> np.ndarray:
        pts = np.zeros((len(ts), 3), dtype=np.float64)
        for idx, tv in enumerate(ts):
            pts[idx] = eval_curve_3d_point(k, float(tv))
        return pts

    # Frame helpers (matching Section 2.1 of manuscript)
    frames_np = {}
    for key in ("b", "a", "2"):
        frames_np[key] = np.array([[fmid(c) for c in row] for row in g.frames[key]], dtype=np.float64)

    def proj_np(key: str, pts3: np.ndarray) -> np.ndarray:
        uvh = pts3 @ frames_np[key].T
        if key == "2":
            uvh[:, 1] += math.sqrt(3.0) / 2.0
        return uvh

    def lift_np(face_id: int, uv: np.ndarray, h_vals: np.ndarray) -> np.ndarray:
        key = "2" if face_id else "b"
        Fmat = frames_np[key]
        uvh = np.column_stack([uv[:, 0], uv[:, 1], h_vals])
        if face_id == 1:
            uvh[:, 1] -= math.sqrt(3.0) / 2.0
        return uvh @ Fmat

    # Sample exact curves on the Goal B knots (21 knots for 2D atlas) and fine grid (n_grid for 3D)
    gb_cert = json.loads((CERT_B / "goal_b_coercivity_cert.json").read_text(encoding="utf-8"))
    knots = np.array([float(Fraction(s)) for s in gb_cert["knots"]], dtype=np.float64)

    e12_k = sample_curve("12", knots)
    e24_k = sample_curve("24", knots)
    e48_k = sample_curve("48", knots)
    v22_val = fmid(g.corners[1][2].v)
    e8_uv_k = np.column_stack([np.zeros_like(knots), knots * v22_val])
    e8_k = lift_np(1, e8_uv_k, np.zeros_like(knots))

    # Planar projections of curves for the 3 fundamental Coons squares (Appendix B.1)
    # F1+: corners (P00=CA, P10=S, P01=U, P11=A) -> bottom=line, left=e48a, right=e12, top=-e48b
    e12_f1 = proj_np("b", e12_k)[:, :2]
    e48_f1a = proj_np("a", e48_k)[:, :2]
    e48_f1b = proj_np("b", e48_k)[:, :2]

    # F2+: corners (P00=O2, P10=D, P01=U, P11=A) -> bottom=line, left=e8, right=e24, top=-e48_2
    e24_f2 = proj_np("2", e24_k)[:, :2]
    e48_f2 = proj_np("2", e48_k)[:, :2]

    # F3_q: in centered mirror coordinates (y, 1 - z)
    # corners (P00=(0,0), P10=(0.5,0), P01=(0,1-z(S)), P11=(bk, 1-ak))
    # bottom=line, left=line, right=flat24, top=flat12
    flat12 = np.column_stack([e12_k[:, 1], 1.0 - e12_k[:, 2]])
    flat24 = np.column_stack([e24_k[:, 1], 1.0 - e24_k[:, 2]])

    def coons_mesh(s_arr: np.ndarray, t_arr: np.ndarray, bot: np.ndarray, top: np.ndarray,
                   lft: np.ndarray, rgt: np.ndarray) -> np.ndarray:
        P00, P10, P01, P11 = bot[0], bot[-1], top[0], top[-1]
        S, T = np.meshgrid(s_arr, t_arr, indexing="ij")
        return (
            (1.0 - T)[:, :, None] * bot[:, None, :]
            + T[:, :, None] * top[:, None, :]
            + (1.0 - S)[:, :, None] * lft[None, :, :]
            + S[:, :, None] * rgt[None, :, :]
            - (
                (1.0 - S)[:, :, None] * (1.0 - T)[:, :, None] * P00
                + S[:, :, None] * (1.0 - T)[:, :, None] * P10
                + (1.0 - S)[:, :, None] * T[:, :, None] * P01
                + S[:, :, None] * T[:, :, None] * P11
            )
        )

    # 2D N=20 Coons meshes for Figure 1 bottom row
    f1_bot_k = (1.0 - knots)[:, None] * e48_f1a[0] + knots[:, None] * e12_f1[0]
    f1_uv_k = coons_mesh(knots, knots, f1_bot_k, e48_f1b[::-1], e48_f1a, e12_f1)

    f2_bot_k = (1.0 - knots)[:, None] * np.array([0.0, 0.0]) + knots[:, None] * e24_f2[0]
    f2_uv_k = coons_mesh(knots, knots, f2_bot_k, e48_f2[::-1], e8_uv_k, e24_f2)

    f3_bot_k = (1.0 - knots)[:, None] * np.array([0.0, 0.0]) + knots[:, None] * flat24[0]
    f3_lft_k = (1.0 - knots)[:, None] * np.array([0.0, 0.0]) + knots[:, None] * flat12[0]
    f3_uv_k = coons_mesh(knots, knots, f3_bot_k, flat12, f3_lft_k, flat24)

    # 3D uniform-ish subsample for crisp 3D cell rendering (11x11 from selected knot indices)
    idx_3d = np.array([0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20], dtype=int)
    ng = len(idx_3d)

    def eval_surface_3d(face_id: int, uv_sub: np.ndarray) -> np.ndarray:
        flat = uv_sub.reshape(-1, 2)
        hs = np.zeros(len(flat), dtype=np.float64)
        for m in range(len(flat)):
            # Nudge exact corner endpoints slightly inward for graph evaluation stability
            u_pt, v_pt = float(flat[m, 0]), float(flat[m, 1])
            hs[m] = eval_height(face_id, u_pt, v_pt)
        return lift_np(face_id, flat, hs).reshape(ng, ng, 3)

    # Slightly pull boundary points inward by 1e-4 only for interior height eval,
    # then pin exact boundary curves on the outer rim for watertight edges!
    def build_watertight_3d(face_id: int, uv_full: np.ndarray, edge_top: np.ndarray,
                            edge_lft: np.ndarray, edge_rgt: np.ndarray) -> np.ndarray:
        uv_sub = uv_full[np.ix_(idx_3d, idx_3d)].copy()
        ctr = np.mean(uv_sub.reshape(-1, 2), axis=0)
        uv_eval = uv_sub * (1.0 - 1e-4) + ctr[None, None, :] * 1e-4
        X3 = eval_surface_3d(face_id, uv_eval)
        # Snap exact welded curves onto the outer edges
        X3[:, -1, :] = edge_top[idx_3d]
        X3[0, :, :] = edge_lft[idx_3d]
        X3[-1, :, :] = edge_rgt[idx_3d]
        return X3

    C_op = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    e48_1a_3d = e48_k @ C_op.T  # C(Gamma) lies on F1 along edge a

    X1_3d = build_watertight_3d(0, f1_uv_k, e48_k[::-1], e48_1a_3d, e12_k)
    X2_3d = build_watertight_3d(1, f2_uv_k, e48_k[::-1], e8_k, e24_k)
    f3_sub = f3_uv_k[np.ix_(idx_3d, idx_3d)]
    X3_3d = np.stack([np.zeros((ng, ng)), f3_sub[:, :, 0], 1.0 - f3_sub[:, :, 1]], axis=-1)

    patches = [
        {
            "fid": 0,
            "X_grid": X1_3d,
            "centroid": np.mean(X1_3d.reshape(-1, 3), axis=0),
            "cell_pair": (0, 2),
            "true_edges": [e12_k, e48_k, e48_1a_3d],
            "true_k4_corners": [e48_1a_3d[0], e48_1a_3d[-1], e12_k[-1]],
        },
        {
            "fid": 1,
            "X_grid": X2_3d,
            "centroid": np.mean(X2_3d.reshape(-1, 3), axis=0),
            "cell_pair": (2, 6),
            "true_edges": [e24_k, e48_k, e8_k],
            "true_k4_corners": [e24_k[0], e24_k[-1], e8_k[-1]],
        },
        {
            "fid": 2,
            "X_grid": X3_3d,
            "centroid": np.mean(X3_3d.reshape(-1, 3), axis=0),
            "cell_pair": (3, 2),
            "true_edges": [e12_k, e24_k],
            "true_k4_corners": [e24_k[0], e12_k[-1], e24_k[-1]],
        },
    ]

    # Tip centers and certified inner radii a_i from goal_b_coercivity_cert.json
    caps = gb_cert["caps"]
    tips_2d = [
        # F1+: c0=(00), c1=(01), c2=(11)
        [(f1_uv_k[0, 0], float(Fraction(caps[0][0][0])), "c0 (24k)"),
         (f1_uv_k[0, -1], float(Fraction(caps[0][1][0])), "c1 (16i)"),
         (f1_uv_k[-1, -1], float(Fraction(caps[0][2][0])), "c2 (24k)")],
        # F2+: c0=(10), c1=(11), c2=(01)
        [(f2_uv_k[-1, 0], float(Fraction(caps[1][0][0])), "c0 (6d)"),
         (f2_uv_k[-1, -1], float(Fraction(caps[1][1][0])), "c1 (24k)"),
         (f2_uv_k[0, -1], float(Fraction(caps[1][2][0])), "c2 (16i)")],
        # F3_q: c0=(10), c1=(11)
        [(f3_uv_k[-1, 0], float(Fraction(caps[2][0][0])), "c0 (6d)"),
         (f3_uv_k[-1, -1], float(Fraction(caps[2][1][0])), "c1 (24k)")],
    ]

    return {
        "patches": patches,
        "uv_meshes": [f1_uv_k, f2_uv_k, f3_uv_k],
        "tips_2d": tips_2d,
        "knots": knots,
    }


def stamp_lifted_cells(patches: list[dict]) -> dict[int, list[dict]]:
    oh48 = build_group_oh_48()
    cell_patches: dict[int, list[dict]] = {b: [] for b in range(8)}
    seen = set()

    for pf in patches:
        fid_orb = pf["fid"]
        c0_ref, c1_ref = pf["cell_pair"]
        Xg = pf["X_grid"]
        ng = Xg.shape[0]
        X_flat = Xg.reshape(-1, 3)
        k4_ref = np.array(pf["true_k4_corners"], dtype=np.float64)

        for R_op, t_op in oh48:
            c_img = (R_op @ pf["centroid"] + t_op) % 2.0
            pk = (fid_orb, mod2_key(c_img, 1e4))
            if pk in seen:
                continue
            seen.add(pk)

            c0_img = CELL_KEY_MAP[mod2_key(R_op @ CELL_CENTERS[c0_ref] + t_op, 1e4)]
            c1_img = CELL_KEY_MAP[mod2_key(R_op @ CELL_CENTERS[c1_ref] + t_op, 1e4)]

            X_i = (X_flat @ R_op.T + t_op[None, :]).reshape(ng, ng, 3)
            edges_i = [Xe @ R_op.T + t_op[None, :] for Xe in pf["true_edges"]]
            k4_i = k4_ref @ R_op.T + t_op[None, :]

            for cell_id in (c0_img, c1_img):
                ctr = CELL_CENTERS[cell_id]
                shift = -2.0 * np.round((np.mean(X_i.reshape(-1, 3), axis=0) - ctr) / 2.0)
                cell_patches[cell_id].append({
                    "fid_orb": fid_orb,
                    "X_grid": X_i + shift[None, None, :],
                    "edges": [Xe + shift[None, :] for Xe in edges_i],
                    "k4_corners": k4_i + shift[None, :],
                })

    assert len(seen) == 120, f"Expected 120 patches, got {len(seen)}"
    return cell_patches


def render_3d_cell(ax, plist: list[dict], center: np.ndarray, light_dir: np.ndarray,
                   expected_verts: int) -> None:
    orb_base_rgb = {
        0: np.array([0.20, 0.47, 0.76]),  # F1 blue
        1: np.array([0.13, 0.63, 0.48]),  # F2 teal
        2: np.array([0.89, 0.65, 0.12]),  # F3 gold
    }
    quads = []
    qcolors = []
    ld = light_dir / np.linalg.norm(light_dir)

    for p in plist:
        Xg = p["X_grid"] - center[None, None, :]
        base = orb_base_rgb[p["fid_orb"]]
        ng = Xg.shape[0]
        for i in range(ng - 1):
            for j in range(ng - 1):
                p00, p10, p11, p01 = Xg[i, j], Xg[i + 1, j], Xg[i + 1, j + 1], Xg[i, j + 1]
                qctr = 0.25 * (p00 + p10 + p11 + p01)
                nrm = np.cross(p10 - p00, p01 - p00)
                nl = np.linalg.norm(nrm)
                if nl > 1e-12:
                    nrm = nrm / nl
                    if np.dot(nrm, qctr) < 0:
                        nrm = -nrm
                shade = 0.60 + 0.38 * max(0.0, float(np.dot(nrm, ld)))
                rgb = np.clip(base * shade, 0.0, 1.0)
                quads.append([p00, p10, p11, p01])
                qcolors.append((rgb[0], rgb[1], rgb[2], 0.93))

    coll = Poly3DCollection(quads, facecolors=qcolors, edgecolors="none", linewidths=0.0)
    ax.add_collection3d(coll)

    v_pts = []
    for p in plist:
        for Xe in p["edges"]:
            Xec = Xe - center[None, :]
            ax.plot(Xec[:, 0], Xec[:, 1], Xec[:, 2], color="#14181c", lw=1.15, zorder=10)
        for vk in p["k4_corners"]:
            v_pts.append(vk - center)

    uniq_v = []
    for v in v_pts:
        if not any(np.linalg.norm(v - u) < 3e-3 for u in uniq_v):
            uniq_v.append(v)
    assert len(uniq_v) == expected_verts, f"Expected {expected_verts} K_4 vertices, got {len(uniq_v)}"
    uv_arr = np.array(uniq_v)
    ax.scatter(uv_arr[:, 0], uv_arr[:, 1], uv_arr[:, 2], s=20, color="#111111",
               edgecolors="#ffffff", linewidths=0.5, depthshade=False, zorder=15)

    lim = 0.63
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax.set_box_aspect((1.0, 1.0, 1.0))
    ax.view_init(elev=22, azim=34)
    ax.set_axis_off()


# ---------------------------------------------------------------------------
# Figure 1: 3D Curved Chambers + 2D Graded Coons Atlas with Dual Hardy Caps
# ---------------------------------------------------------------------------

def make_fig1() -> None:
    geom = evaluate_v2_welded_geometry()
    cells = stamp_lifted_cells(geom["patches"])

    fig = plt.figure(figsize=(8.6, 6.7))
    gs = fig.add_gridspec(2, 6, height_ratios=[1.12, 1.0], hspace=0.22, wspace=0.45)

    # Row 1: 3D Z12 and Z14 chambers
    ax_z12 = fig.add_subplot(gs[0, 0:3], projection="3d")
    ax_z14 = fig.add_subplot(gs[0, 3:6], projection="3d")

    light = np.array([0.45, 0.35, 0.82])
    render_3d_cell(ax_z12, cells[0], CELL_CENTERS[0], light, expected_verts=20)
    render_3d_cell(ax_z14, cells[2], CELL_CENTERS[2], light, expected_verts=24)

    ax_z12.set_title(r"(a) Curved $Z_{12}$ Chamber (12 $F_1$, 20 $K_4$ vertices)", pad=0, y=0.98)
    ax_z14.set_title(r"(b) Curved $Z_{14}$ Chamber (4 $F_1$, 8 $F_2$, 2 $F_3$, 24 $K_4$)", pad=0, y=0.98)

    # Shared legend centered between row 1 and row 2
    legend_handles = [
        mpatches.Patch(facecolor=C_F1, edgecolor=C_DARK, lw=0.6, label=r"$F_1$ (24 curved pentagons, $\Delta p^*\neq 0$)"),
        mpatches.Patch(facecolor=C_F2, edgecolor=C_DARK, lw=0.6, label=r"$F_2$ (24 minimal pentagons, $H=0$)"),
        mpatches.Patch(facecolor=C_F3, edgecolor=C_DARK, lw=0.6, label=r"$F_3$ (6 planar hexagons, $A\equiv 0$)"),
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor="#111111",
                   markeredgecolor="#ffffff", markersize=6, label=r"Tetrahedral $K_4$ vertices ($24k,16i,6d$)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="center",
        bbox_to_anchor=(0.50, 0.515),
        ncol=2,
        frameon=True,
        facecolor="#fbfcfd",
        edgecolor="#cfd6dd",
        framealpha=0.95,
        columnspacing=1.3,
        handlelength=1.4,
    )

    # Row 2: 3 fundamental Coons charts with N=20 graded mesh + inner/outer Hardy disks
    chart_specs = [
        ("(c) $F_1^+$ (48 copies)", C_F1, (r"$u_1$", r"$v_1$"),
         [("bottom", "sym.", (0.0, -0.052)), ("left", r"$e_{48a}$", (-0.070, 0.025)),
          ("top", r"$e_{48b}$", (0.02, 0.045)), ("right", r"$e_{12}$", (0.068, 0.0))]),
        ("(d) $F_2^+$ (48 copies)", C_F2, (r"$u_2$", r"$v_2$"),
         [("bottom", "mirror", (0.0, -0.052)), ("left", r"$e_8$", (-0.068, 0.0)),
          ("top", r"$e_{48}$", (-0.03, 0.048)), ("right", r"$e_{24}$", (0.072, -0.010))]),
        ("(e) $F_3^q$ (24 copies)", C_F3, (r"$y$", r"$1-z$"),
         [("bottom", "sym.", (0.0, -0.044)), ("left", "sym.", (-0.058, 0.0)),
          ("top", r"flat $e_{12}$", (0.0, 0.042)), ("right", r"flat $e_{24}$", (0.088, 0.01))]),
    ]

    for idx, (title, face_col, (xl, yl), side_lbls) in enumerate(chart_specs):
        ax = fig.add_subplot(gs[1, 2 * idx:2 * idx + 2])
        uv = geom["uv_meshes"][idx]
        n = uv.shape[0] - 1  # 20

        # Filled polygon backdrop
        poly_pts = np.vstack([uv[:, 0], uv[-1, 1:], uv[-2::-1, -1], uv[0, -2::-1]])
        ax.fill(poly_pts[:, 0], poly_pts[:, 1], facecolor=face_col, alpha=0.14, edgecolor="none", zorder=1)

        # Graded N=20 grid lines + triangle diagonals
        segs = []
        for i in range(n + 1):
            for j in range(n):
                segs.append([uv[i, j], uv[i, j + 1]])
                segs.append([uv[j, i], uv[j + 1, i]])
        diag_segs = []
        for i in range(n):
            for j in range(n):
                if (i, j) in ((0, n - 1), (n - 1, 0)):
                    diag_segs.append([uv[i + 1, j], uv[i, j + 1]])
                else:
                    diag_segs.append([uv[i, j], uv[i + 1, j + 1]])

        ax.add_collection(LineCollection(diag_segs, colors=face_col, linewidths=0.22, alpha=0.35, zorder=2))
        ax.add_collection(LineCollection(segs, colors=face_col, linewidths=0.45, alpha=0.65, zorder=3))

        # Bold outer boundary
        ax.plot(poly_pts[:, 0], poly_pts[:, 1], color=C_DARK, lw=1.25, zorder=5)

        # Clip Hardy disks strictly to the domain polygon for clean geometric reading
        clip_poly = mpatches.Polygon(poly_pts, closed=True, transform=ax.transData)
        for center_pt, a_rad, tlbl in geom["tips_2d"][idx]:
            outer = Circle(center_pt, 0.085, facecolor=C_ORANGE, edgecolor=C_ORANGE,
                           alpha=0.20, lw=1.0, ls="--", zorder=4)
            outer_edge = Circle(center_pt, 0.085, facecolor="none", edgecolor=C_ORANGE,
                                lw=1.05, ls="--", zorder=6)
            inner = Circle(center_pt, max(a_rad, 0.008), facecolor=C_RED, edgecolor=C_RED,
                           alpha=0.85, lw=0.7, zorder=7)
            for patch in (outer, outer_edge, inner):
                ax.add_patch(patch)
                patch.set_clip_path(clip_poly)
            ax.plot(center_pt[0], center_pt[1], "o", color="#111111", ms=3.2, zorder=8)

        # Side annotations positioned near side midpoints
        mid_pts = {
            "bottom": uv[n // 2, 0],
            "top": uv[n // 2, -1],
            "left": uv[0, n // 2],
            "right": uv[-1, n // 2],
        }
        for side_name, text, (dx, dy) in side_lbls:
            mp = mid_pts[side_name]
            rot = 90 if (idx == 2 and side_name == "left") else 0
            ax.text(mp[0] + dx, mp[1] + dy, text, fontsize=7.9, color=C_DARK,
                    ha="center", va="center", rotation=rot, zorder=9)

        ax.set_aspect("equal")
        xs, ys = poly_pts[:, 0], poly_pts[:, 1]
        if idx == 0:
            ax.set_xlim(-0.56, 0.42)
            ax.set_ylim(-0.10, 0.50)
        elif idx == 1:
            ax.set_xlim(-0.14, 0.84)
            ax.set_ylim(-0.10, 0.48)
        else:
            ax.set_xlim(-0.11, 0.65)
            ax.set_ylim(-0.08, 0.44)
        ax.set_xlabel(xl, labelpad=2)
        ax.set_ylabel(yl, labelpad=2)
        ax.set_title(title, pad=5, fontsize=9.8)
        ax.grid(True, linestyle=":", alpha=0.30)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    # Bottom caption strip inside figure explaining disks + mesh
    fig.text(
        0.50, 0.012,
        r"Graded $N=20$ Coons mesh ($96{,}000$ triangles): "
        r"crimson = inner tip caps $B_{a_i}$; dashed orange = disjoint outer Hardy disks ($b=0.085$, min gap $\geq 0.3175 > 2b$).",
        ha="center", va="bottom", fontsize=7.9, color=C_GRAY,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fbfcfd", edgecolor="#d8dee4", lw=0.7),
    )

    save_fig(fig, "fig1_wp_geometry_and_coons_atlas")


# ---------------------------------------------------------------------------
# Figure 2: Goal A Contraction Hierarchy & Curved Kelvin Benchmark Comparison
# ---------------------------------------------------------------------------

def make_fig2() -> None:
    ga = json.loads((CERT_A / "goal_a_master_cert.json").read_text(encoding="utf-8"))
    join = json.loads(JOIN_JSON.read_text(encoding="utf-8"))
    ssot = json.loads(SSOT_JSON.read_text(encoding="utf-8"))
    cd = ga["closure_direct"]
    co = ga["closure_orthogonal_sanity"]

    fig = plt.figure(figsize=(8.6, 4.95))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], hspace=0.46, wspace=0.30)

    # --- Panel (a1): Log-scale radius ladder (all upper bounds read verbatim from SSOT) ---
    ax_rad = fig.add_subplot(gs[0, 0])
    radii = [
        (r"Initial residual $\eta_{J_K}$", cd["eta_JK_upper"], C_GRAY,
         r"$\leq " + ssot["PubConstEtaJKUpper"]["value"] + r"$"),
        (r"Existence radius $r_{\mathrm{exist}}$", cd["r_exist_upper"], C_F1,
         r"$\leq " + ssot["PubConstRExistRounded"]["value"] + r"$"),
        (r"NK bound $2M_R\eta_{J_K}$", cd["twice_M_R_eta_upper"], "#4a90c2",
         r"$\leq " + ssot["PubConstTwiceMREtaUpper"]["value"] + r"$"),
        (r"Full-ball uniq. $r_{\mathrm{uniq}}$", 1e-7, C_F2, r"$= 10^{-7}$ (via B)"),
        (r"Embeddedness $r_{\mathrm{embed}}$", 1e-6, C_F3, r"$= 10^{-6}$ ($\deg=1$)"),
    ]
    y_pos = np.arange(len(radii))
    vals = [r[1] for r in radii]
    cols = [r[2] for r in radii]
    x_floor = 1e-13
    ax_rad.barh(y_pos, [v - x_floor for v in vals], left=x_floor, color=cols,
                height=0.58, edgecolor=C_DARK, lw=0.65, alpha=0.90)
    ax_rad.set_xscale("log")
    ax_rad.set_xlim(x_floor, 1.2e-2)
    ax_rad.set_xticks([1e-12, 1e-10, 1e-8, 1e-6, 1e-4])
    ax_rad.set_yticks(y_pos)
    ax_rad.set_yticklabels([r[0] for r in radii], fontsize=8.4)
    ax_rad.invert_yaxis()
    ax_rad.set_xlabel(r"Certified norm / ball radius in $\mathcal{X}$ (log scale)")
    ax_rad.set_title("(a) Nested Goal A Radii & Contraction Bounds", pad=7)
    ax_rad.grid(True, axis="x", linestyle=":", alpha=0.40)
    ax_rad.spines["top"].set_visible(False)
    ax_rad.spines["right"].set_visible(False)
    for i, (_, val, _, lbl) in enumerate(radii):
        ax_rad.text(val * 1.45, i, lbl, va="center", ha="left", fontsize=7.8, color=C_DARK)

    # --- Panel (a2): Dimensionless contractions strictly < 1 (all verbatim SSOT ceilings) ---
    ax_con = fig.add_subplot(gs[1, 0])
    rho_val = float(Fraction(join["goal_a_summary"]["rho_conservative"]))
    rev_val = float(Fraction(join["goal_a_summary"]["reverse_neumann_conservative"]))
    uniq_val = float(Fraction(join["goal_a_summary"]["uniqueness_contraction_conservative"]))
    contractions = [
        (r"Neumann $q = \|\mathrm{Id}-CW_h\|$", cd["q_upper"], C_F1, ssot["PubConstQUpper"]["value"]),
        (r"Perturbation $\rho = \|(S-L)R\|$", rho_val, "#4a90c2", ssot["PubConstUniqRhoUp"]["value"]),
        (r"Direct NK $h_{\mathrm{NK}}$", cd["h_NK_upper"], C_F2, ssot["PubConstHNKUpper"]["value"]),
        (r"Reverse $\rho/(1-\rho)$", rev_val, "#58a88d", ssot["PubConstUniqRevUp"]["value"]),
        (r"Orth. sanity $h_{\mathrm{NK}}^{\perp}$", co["h_NK_upper"], C_GRAY, ssot["PubConstHNKOrthUpper"]["value"]),
        (r"Full-ball $M_R L_{\mathcal{L}}\cdot 10^{-7}$", uniq_val, C_ORANGE, ssot["PubConstUniqFullBallUp"]["value"]),
    ]
    yc = np.arange(len(contractions))
    ax_con.barh(yc, [c[1] for c in contractions], color=[c[2] for c in contractions],
                height=0.60, edgecolor=C_DARK, lw=0.6, alpha=0.90)
    ax_con.axvline(1.0, color=C_RED, lw=1.35, ls="--", zorder=5)
    ax_con.text(1.018, 0.22, "threshold = 1", color=C_RED, fontsize=7.7, va="top", ha="left", rotation=90)
    ax_con.set_xlim(0.0, 1.25)
    ax_con.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_con.set_yticks(yc)
    ax_con.set_yticklabels([c[0] for c in contractions], fontsize=8.2)
    ax_con.invert_yaxis()
    ax_con.set_xlabel("Certified upper bound (strictly $< 1$)")
    ax_con.grid(True, axis="x", linestyle=":", alpha=0.40)
    ax_con.spines["top"].set_visible(False)
    ax_con.spines["right"].set_visible(False)
    for i, (_, val, _, txt) in enumerate(contractions):
        ax_con.text(val + 0.014, i, txt, va="center", ha="left", fontsize=7.6, color=C_DARK)

    # --- Panel (b1): Specific interfacial area vs Curved Kelvin ---
    ax_area = fig.add_subplot(gs[0, 1])
    sc_lo_s = ssot["PubConstScellLo"]["value"]
    sc_hi_s = ssot["PubConstScellHi"]["value"]
    sk_lo_s = ssot["PubConstSKelvinLo"]["value"]
    sk_hi_s = ssot["PubConstSKelvinHi"]["value"]
    margin_s = ssot["PubConstKelvinMarginLo"]["value"]
    sc_lo, sc_hi = float(sc_lo_s), float(sc_hi_s)
    sk_lo, sk_hi = float(sk_lo_s), float(sk_hi_s)
    sc_mid = 0.5 * (sc_lo + sc_hi)
    sk_mid = 0.5 * (sk_lo + sk_hi)

    ax_area.errorbar([sc_mid], [0], xerr=[[sc_mid - sc_lo], [sc_hi - sc_mid]],
                     fmt="o", color=C_F1, ecolor=C_F1, ms=7.5, lw=2.2, capsize=4, zorder=6)
    ax_area.errorbar([sk_mid], [1], xerr=[[sk_mid - sk_lo], [sk_hi - sk_mid]],
                     fmt="s", color=C_RED, ecolor=C_RED, ms=7.2, lw=2.2, capsize=4, zorder=6)

    # Shaded gap band
    ax_area.axvspan(sc_hi, sk_lo, color=C_F2, alpha=0.14, zorder=1)
    ax_area.annotate(
        "", xy=(sk_lo, 0.66), xytext=(sc_hi, 0.66),
        arrowprops=dict(arrowstyle="<->", color=C_F2, lw=1.5),
    )
    ax_area.text(
        0.5 * (sc_hi + sk_lo), 0.34,
        f"Certified beat\n$\\geq {margin_s}$\n($-0.338\\%$)",
        ha="center", va="center", fontsize=8.1, color="#126b50", fontweight="bold",
    )

    ax_area.text(sc_mid + 0.0028, -0.34, f"[{sc_lo_s}, {sc_hi_s}]",
                 ha="center", va="bottom", fontsize=7.1, color=C_F1)
    ax_area.text(sk_mid - 0.0028, 1.34, f"[{sk_lo_s}, {sk_hi_s}]",
                 ha="center", va="top", fontsize=7.1, color=C_RED)

    ax_area.set_yticks([0, 1])
    ax_area.set_yticklabels(["Weaire\u2013Phelan\n" + r"$S_{\mathrm{cell}}(\mathcal{E}^*)$",
                             "Curved Kelvin\n" + r"$S_{\mathrm{Kelvin}}$ (S19a)"], fontsize=8.6)
    ax_area.set_ylim(-0.60, 1.60)
    ax_area.set_xlim(5.280, 5.315)
    ax_area.set_xlabel(r"Specific interfacial area per unit-volume chamber")
    ax_area.set_title("(b) Area Comparison vs. Curved Kelvin & Breakdown", pad=7)
    ax_area.grid(True, axis="x", linestyle=":", alpha=0.40)
    ax_area.spines["top"].set_visible(False)
    ax_area.spines["right"].set_visible(False)

    # --- Panel (b2): Exact area decomposition by face family ---
    ax_dec = fig.add_subplot(gs[1, 1])
    a1_6 = 6.0 * 0.43801317403226
    a2_6 = 6.0 * 0.30522875295861
    a3_6 = 6.0 * 0.13814790518998
    tot = a1_6 + a2_6 + a3_6

    ax_dec.barh([0], [a1_6], color=C_F1, height=0.48, edgecolor=C_DARK, lw=0.65, label=r"$F_1$: $6A_1$")
    ax_dec.barh([0], [a2_6], left=[a1_6], color=C_F2, height=0.48, edgecolor=C_DARK, lw=0.65, label=r"$F_2$: $6A_2$")
    ax_dec.barh([0], [a3_6], left=[a1_6 + a2_6], color=C_F3, height=0.48, edgecolor=C_DARK, lw=0.65, label=r"$F_3$: $6A_{3,q}$")

    ax_dec.text(a1_6 * 0.5, 0, f"$F_1$\n{a1_6:.3f} ({100*a1_6/tot:.1f}%)",
                ha="center", va="center", color="white", fontsize=8.1, fontweight="bold")
    ax_dec.text(a1_6 + a2_6 * 0.5, 0, f"$F_2$\n{a2_6:.3f} ({100*a2_6/tot:.1f}%)",
                ha="center", va="center", color="white", fontsize=8.1, fontweight="bold")
    ax_dec.text(a1_6 + a2_6 + a3_6 * 0.5, 0, f"$F_3$\n{a3_6:.3f}",
                ha="center", va="center", color=C_DARK, fontsize=7.9, fontweight="bold")

    ax_dec.set_xlim(0, 5.55)
    ax_dec.set_ylim(-0.62, 0.72)
    ax_dec.set_yticks([])
    ax_dec.set_xlabel(r"Contribution to $S_{\mathrm{cell}}(\tilde{u}) = 6(A_1+A_2+A_{3,q})$")
    ax_dec.spines["top"].set_visible(False)
    ax_dec.spines["right"].set_visible(False)
    ax_dec.spines["left"].set_visible(False)
    ax_dec.grid(True, axis="x", linestyle=":", alpha=0.35)
    ax_dec.text(
        0.02, 0.52,
        r"$|\Delta S_{\mathrm{cell}}| \leq " + ssot["PubConstAreaDriftUpper"]["value"] + r"$ at $r_{\mathrm{exist}}$ "
        r"(gap $>13{,}100\times$ half-width)",
        ha="left", va="center", fontsize=7.7, color=C_GRAY,
        bbox=dict(boxstyle="round,pad=0.25", facecolor=C_LIGHT, edgecolor="#d4dbe2", lw=0.6),
    )
    ax_dec.text(
        0.02, -0.45,
        r"$P_* = 4 S_{\mathrm{cell}}(\mathcal{E}^*) \in [" + ssot["PubConstPStarLo"]["value"] + r",\,"
        + ssot["PubConstPStarHi"]["value"] + r"]$  |  $797$ cols, $69$ pins",
        ha="left", va="center", fontsize=7.6, color=C_NAVY,
    )

    save_fig(fig, "fig2_goal_a_nk_closure_and_kelvin")


# ---------------------------------------------------------------------------
# Figure 3: Goal B Eight D4h Sectors & 128 Signed Regular-Arc Robin Intervals
# ---------------------------------------------------------------------------

def make_fig3() -> None:
    gb = json.loads((CERT_B / "goal_b_coercivity_cert.json").read_text(encoding="utf-8"))
    knots = [float(Fraction(s)) for s in gb["knots"]]

    fig = plt.figure(figsize=(8.6, 4.95))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 0.90], width_ratios=[1.05, 1.05],
                          hspace=0.26, wspace=0.28)

    # --- Panel (a): All 8 D4h sectors spanning both rows on the left ---
    ax_sec = fig.add_subplot(gs[:, 0])
    order = ["++++", "+++-", "++-+", "++--", "--++", "--+-", "---+", "----"]
    mus = [float(Fraction(gb["blocks"][k]["mu"])) for k in order]
    dims = [gb["blocks"][k]["dimension"] for k in order]
    mults = [gb["blocks"][k]["copies"] for k in order]
    ranks = [gb["blocks"][k]["rank"] for k in order]
    budgets = [gb["blocks"][k]["budget"] for k in order]
    mu_cert = float(Fraction(gb["mu_cert"]))

    y = np.arange(len(order))
    bar_cols = []
    for k, b in zip(order, budgets):
        if b > 0:
            bar_cols.append(C_ORANGE)  # sole translation sector ++-+
        elif k == "++++":
            bar_cols.append(C_F1)      # invariant sector proving ker DF(u*)=0
        else:
            bar_cols.append(C_F2)

    base_x = 1.82
    ax_sec.barh(y, [m - base_x for m in mus], left=base_x, height=0.58,
                color=bar_cols, edgecolor=C_DARK, lw=0.65, alpha=0.88, zorder=3)
    ax_sec.axvline(mu_cert, color=C_RED, lw=1.35, ls="--", zorder=5)
    ax_sec.axvline(1.95, color=C_DARK, lw=1.05, ls=":", zorder=4)

    ax_sec.text(mu_cert + 0.004, 7.66, r"$\mu_{\mathrm{cert}} \geq 1.853732$", color=C_RED,
                fontsize=7.3, ha="left", va="bottom", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.90), zorder=6)
    ax_sec.text(1.954, 7.66, r"$\lambda=1.95$", color=C_DARK,
                fontsize=7.6, ha="left", va="bottom",
                bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.90), zorder=6)

    for i, (k, m, d, cp, r, b) in enumerate(zip(order, mus, dims, mults, ranks, budgets)):
        tag = f"{d:,}" + (f"x{cp}" if cp > 1 else "") + f" | r={r}, b={b}"
        if b > 0:
            tag += " (3 T1u)"
        elif k == "++++":
            tag += " (ker=0)"
        ax_sec.text(1.958, i, tag, va="center", ha="left", fontsize=7.5,
                    color=C_ORANGE if b > 0 else (C_F1 if k == "++++" else C_DARK),
                    fontweight="bold" if (b > 0 or k == "++++") else "normal")

    ax_sec.set_yticks(y)
    ax_sec.set_yticklabels(order, fontfamily="monospace", fontsize=8.8)
    ax_sec.invert_yaxis()
    ax_sec.set_xlim(base_x, 2.115)
    ax_sec.set_ylim(7.92, -0.65)
    ax_sec.set_xticks([1.82, 1.85, 1.88, 1.91, 1.95])
    ax_sec.set_xlabel(r"Certified sector lower bound $\mu_B$ on $\mathcal{V}_0 \cap T_{1u}^\perp$")
    ax_sec.set_title(r"(a) Eight $D_{4h}$ Sectors ($145{,}120$ DOFs)", pad=7)
    ax_sec.grid(True, axis="x", linestyle=":", alpha=0.38)
    ax_sec.spines["top"].set_visible(False)
    ax_sec.spines["right"].set_visible(False)

    fig.text(
        0.50, -0.02,
        r"Goal B summary: $c_0 > 0.00394567$ | $32{,}776{,}692$ exact integer $LDL^T$ products | min Gershgorin margin $\geq 2.3835\times 10^{-7}$",
        fontsize=7.9, color=C_NAVY, ha="center", va="top",
        bbox=dict(boxstyle="round,pad=0.28", facecolor=C_LIGHT, edgecolor="#d4dbe2", lw=0.65),
    )

    # --- Panel (b): 128 Certified Signed Robin Intervals (curved top, flat bottom) ---
    robin_by_edge: dict[str, list[tuple[int, float, float]]] = defaultdict(list)
    for (ename, seg_idx), vals in gb["robin"]:
        q_lo = float(Fraction(vals[0]))
        q_hi = float(Fraction(vals[1]))
        robin_by_edge[ename].append((int(seg_idx), q_lo, q_hi))
    for ename in robin_by_edge:
        robin_by_edge[ename].sort()

    def plot_robin_family(ax, ename: str, color: str, label: str, lw: float = 1.25, ls: str = "-") -> None:
        segs = robin_by_edge[ename]
        xs_mid, lo_arr, hi_arr = [], [], []
        for idx, qlo, qhi in segs:
            t0, t1 = knots[idx], knots[idx + 1]
            rect = mpatches.Rectangle(
                (t0, qlo), t1 - t0, max(qhi - qlo, 0.012),
                facecolor=color, edgecolor=color, alpha=0.28, lw=0.45, zorder=3,
            )
            ax.add_patch(rect)
            xs_mid.append(0.5 * (t0 + t1))
            lo_arr.append(qlo)
            hi_arr.append(qhi)
        ax.plot(xs_mid, [0.5 * (a + b) for a, b in zip(lo_arr, hi_arr)],
                color=color, lw=lw, ls=ls, label=label, zorder=4)

    ax_rc = fig.add_subplot(gs[0, 1])
    plot_robin_family(ax_rc, "24", "#0e7c61", r"$24$ on $F_2$ (18 pos.)")
    plot_robin_family(ax_rc, "2", "#2aa1c0", r"$48$ on $F_2$ (18 pos.)", ls="--")
    plot_robin_family(ax_rc, "12", C_F1, r"$12$ on $F_1$ (19 pos.)")
    plot_robin_family(ax_rc, "b", C_ORANGE, r"$48$ on $F_{1b}$ (16 pos., 2 chg.)")
    plot_robin_family(ax_rc, "a", C_RED, r"$48$ on $F_{1a}$ (18 chg.)")
    ax_rc.axhline(0.0, color=C_DARK, lw=0.9, ls="--", zorder=2)

    # Highlight the 2 charged segments on 48 on F1b (j=17 straddles 0, j=18 strictly < 0)
    b_neg_lo = [(idx, qlo, qhi) for idx, qlo, qhi in robin_by_edge["b"] if qlo < 0]
    b_strict_neg = [(idx, qlo, qhi) for idx, qlo, qhi in b_neg_lo if qhi < 0]
    b_straddle = [(idx, qlo, qhi) for idx, qlo, qhi in b_neg_lo if qhi >= 0]
    assert len(b_neg_lo) == 2 and len(b_straddle) == 1 and len(b_strict_neg) == 1
    t_neg_mid = 0.5 * (knots[b_neg_lo[0][0]] + knots[b_neg_lo[-1][0] + 1])
    ax_rc.annotate(
        "2 charged segs. ($q_{\\mathrm{lo}}<0$):\n1 straddles 0, 1 strictly $<0$",
        xy=(t_neg_mid, b_neg_lo[-1][1]),
        xytext=(0.50, -0.45),
        fontsize=6.95, color=C_ORANGE, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.05, connectionstyle="arc3,rad=0.16"),
        bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.88),
        zorder=7,
    )

    ax_rc.set_xlim(0.0, 1.0)
    ax_rc.set_ylim(-1.14, 0.78)
    ax_rc.set_ylabel(r"Curved $q_i$ enclosure")
    ax_rc.set_title("(b) Signed Robin Enclosures $q_i$ (128 Segments)", pad=7)
    ax_rc.legend(loc="lower left", fontsize=6.75, ncol=2, frameon=True,
                 facecolor="#fbfcfd", edgecolor="#d4dbe2", columnspacing=0.55, handlelength=1.1)
    ax_rc.grid(True, linestyle=":", alpha=0.35)
    ax_rc.spines["top"].set_visible(False)
    ax_rc.spines["right"].set_visible(False)
    ax_rc.set_xticklabels([])

    ax_rf = fig.add_subplot(gs[1, 1])
    plot_robin_family(ax_rf, "flat12", C_F3, r"$12$ on $F_3$ (19 chg.)")
    plot_robin_family(ax_rf, "flat24", C_PURPLE, r"$24$ on $F_3$ (18 chg.)")
    ax_rf.axhline(0.0, color=C_DARK, lw=0.9, ls="--", zorder=2)
    ax_rf.set_xlim(0.0, 1.0)
    ax_rf.set_ylim(-1.48, 0.12)
    ax_rf.set_xlabel(r"Normalized arc parameter $t \in [0, 1]$ (regular segments)")
    ax_rf.set_ylabel(r"Flat $F_3$ ($q_3 = -2q_{\mathrm{curv}}$)")
    ax_rf.legend(loc="lower left", fontsize=7.6, ncol=2, frameon=True,
                 facecolor="#fbfcfd", edgecolor="#d4dbe2", columnspacing=0.9, handlelength=1.2)
    ax_rf.grid(True, linestyle=":", alpha=0.35)
    ax_rf.spines["top"].set_visible(False)
    ax_rf.spines["right"].set_visible(False)

    save_fig(fig, "fig3_goal_b_sectors_and_robin")


# ---------------------------------------------------------------------------
# Figure 4: Non-Circular Proof Architecture DAG & Goal C 415 Strict Gates
# ---------------------------------------------------------------------------

def make_fig4() -> None:
    gc = json.loads((CERT_C / "goal_c_gates_cert.json").read_text(encoding="utf-8"))

    # Two-row layout with explicit axes geometry so Panel (a) spans the full width
    # centered over the entire canvas, while Panel (b) leaves crisp left margin for gate names.
    fig = plt.figure(figsize=(8.6, 7.25))
    ax_dag = fig.add_axes([0.02, 0.51, 0.96, 0.45])
    ax_g = fig.add_axes([0.41, 0.11, 0.56, 0.34])

    # --- Panel (a): Clean non-circular proof architecture DAG (full width) ---
    ax_dag.set_xlim(0.0, 16.4)
    ax_dag.set_ylim(0.0, 7.3)
    ax_dag.set_axis_off()
    ax_dag.set_title("(a) Non-Circular Proof Architecture Across Goals A, B, and C", pad=4)

    def draw_box(cx, cy, w, h, title, body, fc, ec, title_col=C_NAVY, lw=1.15):
        box = FancyBboxPatch(
            (cx - w / 2, cy - h / 2), w, h,
            boxstyle="round,pad=0.12,rounding_size=0.20",
            facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3,
        )
        ax_dag.add_patch(box)
        ax_dag.text(cx, cy + h * 0.27, title, ha="center", va="center",
                    fontsize=8.6, fontweight="bold", color=title_col, zorder=4)
        ax_dag.text(cx, cy - h * 0.16, body, ha="center", va="center",
                    fontsize=7.65, color=C_DARK, linespacing=1.32, zorder=4)

    def draw_arrow(p0, p1, col=C_DARK, ls="-", rad=0.0, lbl=None, lbl_pos=None, lbl_col=None):
        arr = FancyArrowPatch(
            p0, p1,
            arrowstyle="-|>,head_length=5.5,head_width=3.2",
            color=col, linestyle=ls, linewidth=1.25,
            connectionstyle=f"arc3,rad={rad}", zorder=5,
        )
        ax_dag.add_patch(arr)
        if lbl and lbl_pos:
            ax_dag.text(lbl_pos[0], lbl_pos[1], lbl, fontsize=7.3,
                        color=lbl_col or col, ha="center", va="center", fontweight="bold",
                        bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.92),
                        zorder=6)

    # Row 1 (top): Goal A Existence & Geometry
    draw_box(8.2, 6.32, 12.2, 1.35,
             "Goal A: Right-Inverse Existence, Embeddedness & Kelvin Area Beat (Sec. 2)",
             "Welded center + 797-col NK ($h_{\\mathrm{NK}}\\leq 0.682123 < 1$); $\\deg=1$ on $B(10^{-6})$; "
             "$S_{\\mathrm{Kelvin}} - S_{\\mathrm{cell}}(\\mathcal{E}^*) \\geq 0.01793566 > 0$\n"
             "(one-sided right-inverse closure: requires NO prior uniqueness or Fredholm index assumption)",
             "#ebf3fa", C_F1, C_F1)

    # Row 2 (middle): 3 columns -> Goal A Uniqueness (left, terminal) <- Goal B (center) | Goal C Gates (right)
    draw_box(2.45, 3.88, 4.45, 1.60,
             "Goal A Uniqueness (Thm 3.8)",
             "Invariant ++++ ($b=0$)\n$\\Rightarrow \\ker D\\mathcal{F}(u^*)=\\{0\\}$\n"
             "$\\Rightarrow R=L^{-1}$, unique in $\\overline{B}(10^{-7})$",
             "#fdf6e9", C_F3, "#9c6c07")

    draw_box(8.05, 3.88, 5.20, 1.60,
             "Goal B: Unrestricted Coercivity (Sec. 3)",
             "$W^{1,1}$ bridge + 96k CR triangles + 8 $D_{4h}$ sectors\n"
             "$32{,}776{,}692$ exact integer $LDL^T$ products\n"
             "$\\lambda_4\\geq 1.853732,\\ c_0 > 3.94567\\times 10^{-3}$",
             "#e8f6f1", C_F2, "#137a5b")

    draw_box(13.75, 3.88, 4.80, 1.60,
             "Goal C: 415 Strict Gates (Sec. 5)",
             "224-bit Arb + FLINT geometry checks\n"
             "C2-B1..B4 & C2-G1..G2 (196) + 219 common\n"
             "22/22 adversarial mutation tests rejected",
             "#f2eef8", C_PURPLE, C_PURPLE)

    # Row 3 (bottom): Stratified C^{1,alpha} (left-center) -> Unrestricted L^1 Minimality (right)
    draw_box(4.85, 1.12, 7.30, 1.66,
             "Stratified $C^{1,\\alpha}$ Local Minimality (Sec. 4\u20135, Thm 1.3)",
             "Pressure-inclusive KNS analyticity + conical tip asymptotics\n"
             "+ Explicit stratified Banach gauge slice (no competitor angle law)\n"
             "$P(\\mathcal{E})-P_* \\geq c_L(\\alpha)D(\\mathcal{E})^2,\\quad c_0/(16P_*) > 1.16579\\times 10^{-5}$",
             "#f4f6f8", C_GRAY, C_NAVY)

    draw_box(12.55, 1.12, 7.20, 1.66,
             "Unrestricted $L^1(\\mathbb{T}^3)$ Minimality (Sec. 6, Thm 1.1(ii))",
             "Global $C^{0,\\beta}\\cap W^{1,5}(\\mathbb{T}^3)$ paired calibration (28 pairs)\n"
             "+ Dual Almgren trees (T1/T2) + KKM centering + 2 selections (LM Thm A)\n"
             "$P(\\mathcal{E})-P_* \\geq c_* D(\\mathcal{E})^2$ (all sufficiently close equal-volume BV clusters)",
             "#eaf5ec", "#1b7a43", "#125c31", lw=1.45)

    # Arrows
    draw_arrow((8.05, 5.52), (8.05, 4.80), C_F1)
    draw_arrow((11.20, 5.52), (13.45, 4.80), C_F1)
    draw_arrow((5.33, 3.88), (4.80, 3.88), C_F3, ls="--",
               lbl="++++", lbl_pos=(5.06, 4.26), lbl_col="#9c6c07")
    draw_arrow((7.10, 2.96), (5.65, 2.08), C_F2, lbl=r"$c_0>0$", lbl_pos=(5.82, 2.60), lbl_col="#137a5b")
    draw_arrow((12.20, 2.96), (8.05, 2.08), C_PURPLE, lbl="C2-B1..B4", lbl_pos=(10.45, 2.62), lbl_col=C_PURPLE)
    draw_arrow((13.75, 2.96), (13.75, 2.08), C_PURPLE, lbl="C2-G1/G2", lbl_pos=(14.72, 2.52), lbl_col=C_PURPLE)
    draw_arrow((8.62, 1.12), (8.88, 1.12), C_NAVY)

    ax_dag.text(2.45, 2.74, "terminal branch (no feedback to B or C)",
                ha="center", va="center", fontsize=7.3, style="italic", color="#9c6c07")

    # --- Panel (b): All 196 Gate-Specific Strict 224-Bit Arb Margins ---
    gate_meta = [
        ("C2-B1", r"Angles & slopes ($\alpha_{\max}>1/2$, corner sines $>0.92$)", C_F1),
        ("C2-B2", r"Edge chords & triples ($c_{\mathrm{edge}}>0.93861$, $c_{\det}>0.81286$)", "#3a84bd"),
        ("C2-B3", r"Curved $K_4$ tip annuli ($r_0=10^{-5}$, $\lambda_{\min}G_v>2.85395$)", C_F2),
        ("C2-B4", r"Flux right-inverse ($R_d=0.14$, $C_{\mathrm{right}}<343.99$, $\sigma_{\min}>0.01037$)", "#45a688"),
        ("C2-G1", r"Coning & chamber lifts (unit support $>0.37$, lift radius $<0.89$)", C_PURPLE),
        ("C2-G2", r"Dual Almgren trees T1/T2 (cross-family gap $>0.584 > 0.2$)", C_ORANGE),
    ]

    rng = np.random.default_rng(13669)
    y_g = np.arange(len(gate_meta))

    for i, (gk, desc, col) in enumerate(gate_meta):
        comps = gc["gates"][gk]["comparisons"]
        dec_margins = [Decimal(v["margin_lower"]) for v in comps.values()]
        margins = np.array([float(d) for d in dec_margins], dtype=np.float64)
        assert np.all(margins > 0.0), f"Non-positive margin in {gk}"
        min_dec = min(dec_margins)
        logm = np.log10(margins)

        q25, q50, q75 = np.percentile(logm, [25, 50, 75])
        ax_g.plot([logm.min(), logm.max()], [i, i], color=col, lw=1.5, alpha=0.60, zorder=2)
        ax_g.add_patch(mpatches.Rectangle((q25, i - 0.19), max(q75 - q25, 0.08), 0.38,
                                          facecolor=col, edgecolor=col, alpha=0.22, lw=0.75, zorder=3))
        jitter = rng.uniform(-0.18, 0.18, size=len(logm))
        ax_g.scatter(logm, i + jitter, s=16, color=col, alpha=0.80, edgecolors="white", lw=0.25, zorder=4)
        ax_g.plot(q50, i, "D", color=C_DARK, ms=4.5, zorder=5)

        ax_g.text(1.25, i, f"n={len(margins):2d} | min $\\geq$ {fmt_sci_floor(min_dec, 3)}",
                  ha="left", va="center", fontsize=7.45, color=col, fontweight="bold")

    ax_g.set_yticks(y_g)
    ax_g.set_yticklabels([f"{gk}: {desc}" for gk, desc, _ in gate_meta], fontsize=7.55)
    ax_g.invert_yaxis()
    ax_g.set_xlim(-12.4, 5.45)
    ax_g.set_xticks([-12, -9, -6, -3, 0])
    ax_g.set_xticklabels([r"$10^{-12}$", r"$10^{-9}$", r"$10^{-6}$", r"$10^{-3}$", r"$10^{0}$"])
    ax_g.set_xlabel(r"Certified lower safety margin (strictly $> 0$, 224-bit Arb; black diamond = median)", fontsize=8.8)
    fig.text(0.50, 0.472,
             "(b) Goal C Strict Gate Safety Margins Across All 6 Geometric Gate Families (415 Total Comparisons)",
             ha="center", va="bottom", fontsize=10.3, color=C_DARK)
    ax_g.grid(True, axis="x", linestyle=":", alpha=0.38)
    ax_g.spines["top"].set_visible(False)
    ax_g.spines["right"].set_visible(False)

    fig.text(
        0.50, 0.015,
        r"Plus $219$ common geometry and pin checks (all $>0$; min $7.28\times 10^{-44}$ on locked weld residual) "
        r"and $22/22$ adversarial mutation tests rejected.",
        ha="center", va="bottom", fontsize=7.9, color=C_NAVY,
        bbox=dict(boxstyle="round,pad=0.28", facecolor=C_LIGHT, edgecolor="#d4dbe2", lw=0.65),
    )

    save_fig(fig, "fig4_proof_dag_and_goal_c_gates")


def main() -> None:
    print("Generating Paper 3 v2.0.0 figures from frozen commit 13c6db9 certificates...")
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("All 4 v2.0.0 vector PDF + 300-DPI PNG figures generated in paper3_v2/figures/.")


if __name__ == "__main__":
    main()
