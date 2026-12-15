#!/usr/bin/env python3
"""
Generate all 4 publication-quality figures for Project Kelvin — Paper 3
directly from the frozen interval-arithmetic JSON certificates in
structures/certificates/ and experiments/results/ and SSOT macros in
paper3/generated/ssot_constants.json.

Outputs (vector PDF figures embedded in main.tex + 300-DPI raster PNG previews)
in paper3/figures/:
  1. fig1_a15_geometry.{pdf,png}
  2. fig2_spectral_coercivity.{pdf,png}
  3. fig3_nonlinear_gauge_and_crosscheck.{pdf,png}
  4. fig4_l1_calibration_and_selection.{pdf,png}

Print-readability design:
  - All figures use compact 8.5–8.6 in canvas widths with 9.8–11.8 pt typography
    so that at LaTeX \\textwidth = 6.5 in (scale ~0.76), every tick, legend,
    formula, and annotation renders crisply at >= 7.5–9.0 pt in print.

Strict isolation:
  - sys.dont_write_bytecode = True prevents writing .pyc into experiments/scripts/
  - Temporary C99 evaluator compiles strictly inside tempfile.TemporaryDirectory()
"""
from __future__ import annotations

import json
import math
import os
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
os.environ["SOURCE_DATE_EPOCH"] = "315532800"
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_paper3_cache")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import PolyCollection
from matplotlib.ticker import FixedFormatter, FixedLocator, NullFormatter
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS_EXP = ROOT / "experiments" / "scripts"
RESULTS_DIR = ROOT / "experiments" / "results"
CERTS_STRUCT = ROOT / "structures" / "certificates"
OUT_DIR = ROOT / "paper3" / "figures"
SSOT_JSON = ROOT / "paper3" / "generated" / "ssot_constants.json"

sys.path.insert(0, str(SCRIPTS_EXP))
import s21_stage0_verify as S21V  # noqa: E402
import s21_gate20b_certify_stability as G20B  # noqa: E402

OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif", "Computer Modern Roman"],
    "mathtext.fontset": "cm",
    "font.size": 10.4,
    "axes.titlesize": 11.4,
    "axes.labelsize": 10.6,
    "xtick.labelsize": 9.8,
    "ytick.labelsize": 9.8,
    "legend.fontsize": 9.8,
    "axes.linewidth": 0.85,
    "grid.linewidth": 0.50,
    "grid.alpha": 0.32,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Colorblind-safe scientific palette
C_F1 = "#2b6cb0"      # rich blue for F1 (curved Z12-Z14 pentagons)
C_F2 = "#1b9e77"      # teal green for F2 (curved Z14-Z14 minimal pentagons)
C_F3 = "#d99b16"      # warm gold for F3 (planar Z14-Z14 hexagons)
C_RED = "#c0392b"
C_ORANGE = "#d95f02"
C_PURPLE = "#6a51a3"
C_DARK = "#1f2428"
C_GRAY = "#5a636a"


def save_fig(fig: plt.Figure, stem: str) -> None:
    pdf_path = OUT_DIR / f"{stem}.pdf"
    png_path = OUT_DIR / f"{stem}.png"
    fig.savefig(
        pdf_path,
        format="pdf",
        bbox_inches="tight",
        pad_inches=0.07,
        metadata={"CreationDate": None, "Producer": "Matplotlib", "Creator": "Matplotlib"},
    )
    fig.savefig(
        png_path,
        format="png",
        bbox_inches="tight",
        pad_inches=0.07,
        dpi=300,
        metadata={"Software": "Matplotlib"},
    )
    plt.close(fig)
    print(f"[OK] Saved vector {pdf_path.name} & 300-DPI raster {png_path.name}")


def eval_patch_regular_grids(n_grid: int = 13) -> tuple[list[dict], list[tuple[str, np.ndarray]]]:
    """
    Evaluate the 3 fundamental Coons patches (F1+, F2+, F3_q) on an n_grid x n_grid
    grid directly from the certified surrogate + LTPS JSONs, and extract the exact
    3D reference positions of the three K_4 vertex orbits (24k, 16i, 6d).
    """
    surr_data = json.loads((CERTS_STRUCT / "s20v2_a15_rect48_y3reg_surrogate.json").read_text(encoding="utf-8"))
    ltps_data = json.loads((CERTS_STRUCT / "s20v2_a15_rect48_y3reg_ltps.json").read_text(encoding="utf-8"))

    with tempfile.TemporaryDirectory() as td:
        lib = S21V.compile_temp_point_lib(Path(td))
        ctx, frames, c_uv, params = S21V.build_surrogate_ctx(lib, surr_data, ltps_data)
        try:
            ts = np.linspace(2.0e-4, 1.0 - 2.0e-4, n_grid)
            e12_uv, _ = S21V.solve_e12_points(lib, ctx, params, ts)
            e24_uv, _ = S21V.solve_e24_points(lib, ctx, frames, c_uv, ts)
            e48_dat = S21V.solve_e48_points(lib, ctx, frames, params, ts)

            fg12 = S21V.face_geom_from_jet(frames, 0, e12_uv, S21V.eval_face_batch(lib, ctx, 0, e12_uv))
            fg24 = S21V.face_geom_from_jet(frames, 1, e24_uv, S21V.eval_face_batch(lib, ctx, 1, e24_uv))
            fg48_1b = S21V.face_geom_from_jet(frames, 0, e48_dat["uv1b"], S21V.eval_face_batch(lib, ctx, 0, e48_dat["uv1b"]))
            fg48_1a = S21V.face_geom_from_jet(frames, 0, e48_dat["uv1a"], S21V.eval_face_batch(lib, ctx, 0, e48_dat["uv1a"]))
            fg48_2 = S21V.face_geom_from_jet(frames, 1, e48_dat["uv2"], S21V.eval_face_batch(lib, ctx, 1, e48_dat["uv2"]))

            V10, V11, V12 = c_uv[0][0], c_uv[0][1], c_uv[0][2]
            V20, V21, V22 = c_uv[1][0], c_uv[1][1], c_uv[1][2]
            A1_uv = (e12_uv[0, 0], 0.0)
            B0_uv = (0.0, V20[1])

            lin = lambda Pa, Pb: (
                np.array(Pa)[None, :] + ts[:, None] * (np.array(Pb) - np.array(Pa))[None, :],
                np.tile(np.array(Pb) - np.array(Pa), (n_grid, 1)),
            )

            def coons_grid(P00, P10, P01, P11, bot, top, lft, rgt):
                S, T = np.meshgrid(ts, ts, indexing="ij")
                P00a, P10a, P01a, P11a = map(np.asarray, (P00, P10, P01, P11))
                uv = (
                    (1.0 - T)[:, :, None] * bot[:, None, :]
                    + T[:, :, None] * top[:, None, :]
                    + (1.0 - S)[:, :, None] * lft[None, :, :]
                    + S[:, :, None] * rgt[None, :, :]
                    - (
                        (1.0 - S)[:, :, None] * (1.0 - T)[:, :, None] * P00a
                        + S[:, :, None] * (1.0 - T)[:, :, None] * P10a
                        + (1.0 - S)[:, :, None] * T[:, :, None] * P01a
                        + S[:, :, None] * T[:, :, None] * P11a
                    )
                )
                return uv.reshape(-1, 2)

            # Patch 0: F1+
            f1_bot, _ = lin(V10, A1_uv)
            f1_top = e48_dat["uv1b"][::-1]
            f1_lft = e48_dat["uv1a"]
            f1_rgt = e12_uv
            uv1 = coons_grid(V10, A1_uv, V11, V12, f1_bot, f1_top, f1_lft, f1_rgt)
            fg1 = S21V.face_geom_from_jet(frames, 0, uv1, S21V.eval_face_batch(lib, ctx, 0, uv1))
            X1_grid = fg1["X"].reshape(n_grid, n_grid, 3)

            # Patch 1: F2+
            f2_bot, _ = lin(B0_uv, V20)
            f2_lft, _ = lin(B0_uv, V22)
            f2_top = e48_dat["uv2"][::-1]
            f2_rgt = e24_uv
            uv2 = coons_grid(B0_uv, V20, V22, V21, f2_bot, f2_top, f2_lft, f2_rgt)
            fg2 = S21V.face_geom_from_jet(frames, 1, uv2, S21V.eval_face_batch(lib, ctx, 1, uv2))
            X2_grid = fg2["X"].reshape(n_grid, n_grid, 3)

            # Patch 2: F3_q
            F3_P00, F3_P10 = (0.0, 0.0), (0.5, 0.0)
            F3_P11 = (params["bk"], 1.0 - params["ak"])
            F3_P01 = (0.0, 1.0 - math.sqrt(5.0) * A1_uv[0])
            f3_bot, _ = lin(F3_P00, F3_P10)
            f3_lft, _ = lin(F3_P00, F3_P01)
            f3_top = np.column_stack([fg12["X"][:, 1], 1.0 - fg12["X"][:, 2]])
            f3_rgt = np.column_stack([fg24["X"][:, 1], 1.0 - fg24["X"][:, 2]])
            yw3 = coons_grid(F3_P00, F3_P10, F3_P01, F3_P11, f3_bot, f3_top, f3_lft, f3_rgt)
            X3_flat = np.column_stack([np.zeros(len(yw3)), yw3[:, 0], 1.0 - yw3[:, 1]])
            X3_grid = X3_flat.reshape(n_grid, n_grid, 3)

            e8_uv, _ = lin(B0_uv, V22)
            fg8 = S21V.face_geom_from_jet(frames, 1, e8_uv, S21V.eval_face_batch(lib, ctx, 1, e8_uv))

            v_24k_ref = np.array([0.0, params["bk"], params["ak"]])
            v_16i_ref = np.array([params["si"], params["si"], params["si"]])
            v_6d_ref = np.array([0.0, 0.5, 1.0])
            k4_seeds = [
                ("24k", v_24k_ref),
                ("16i", v_16i_ref),
                ("6d", v_6d_ref),
            ]

            patches = [
                {
                    "fid": 0,
                    "X_grid": X1_grid,
                    "centroid": np.mean(fg1["X"], axis=0),
                    "face_center": np.array([0.25, 0.0, 0.50]),
                    "cell_pair": (0, 2),
                    "true_edges": [fg12["X"], fg48_1b["X"], fg48_1a["X"]],
                    "true_k4_corners": [fg48_1a["X"][0], fg48_1a["X"][-1], fg12["X"][-1]],
                },
                {
                    "fid": 1,
                    "X_grid": X2_grid,
                    "centroid": np.mean(fg2["X"], axis=0),
                    "face_center": np.array([0.25, 0.50, 0.75]),
                    "cell_pair": (2, 6),
                    "true_edges": [fg24["X"], fg48_2["X"], fg8["X"]],
                    "true_k4_corners": [fg24["X"][0], fg24["X"][-1], fg8["X"][-1]],
                },
                {
                    "fid": 2,
                    "X_grid": X3_grid,
                    "centroid": np.mean(X3_flat, axis=0),
                    "face_center": np.array([0.0, 0.0, 1.0]),
                    "cell_pair": (3, 2),
                    "true_edges": [fg12["X"], fg24["X"]],
                    "true_k4_corners": [fg24["X"][0], fg12["X"][-1], fg24["X"][-1]],
                },
            ]
        finally:
            lib.g20a2a_ctx_destroy(ctx)
    return patches, k4_seeds


def stamp_lifted_cells(patches: list[dict]) -> dict[int, list[dict]]:
    """Stamp all 120 patches on T^3 and lift patches belonging to each cell 0..7."""
    oh48, _ = G20B.build_group_oh_48()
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
            Rf = R_op.astype(np.float64)
            tf = t_op.astype(np.float64)
            c_img = (Rf @ pf["centroid"] + tf) % 2.0
            pk = (fid_orb, G20B.mod2_key(c_img, 1e5))
            if pk in seen:
                continue
            seen.add(pk)

            c0_img = G20B.CELL_KEY_MAP[G20B.mod2_key(Rf @ G20B.CELL_CENTERS[c0_ref] + tf, 1e4)]
            c1_img = G20B.CELL_KEY_MAP[G20B.mod2_key(Rf @ G20B.CELL_CENTERS[c1_ref] + tf, 1e4)]

            X_i = (S21V.rot_vec(X_flat, Rf) + tf[None, :]).reshape(ng, ng, 3)
            edges_i = [S21V.rot_vec(Xe, Rf) + tf[None, :] for Xe in pf["true_edges"]]
            k4_i = S21V.rot_vec(k4_ref, Rf) + tf[None, :]

            for cell_id in (c0_img, c1_img):
                ctr = G20B.CELL_CENTERS[cell_id]
                shift = -2.0 * np.round((np.mean(X_i.reshape(-1, 3), axis=0) - ctr) / 2.0)
                cell_patches[cell_id].append({
                    "fid_orb": fid_orb,
                    "X_grid": X_i + shift[None, None, :],
                    "edges": [Xe + shift[None, :] for Xe in edges_i],
                    "k4_corners": k4_i + shift[None, :],
                })

    assert len(seen) == 120
    return cell_patches


def render_3d_cell(ax, plist: list[dict], center: np.ndarray, light_dir: np.ndarray, expected_n_verts: int) -> None:
    """Render curved shaded quads, triple-junction curves, and exact K_4 vertices of a lifted 3D cell."""
    orb_base_rgb = {
        0: np.array([0.22, 0.49, 0.78]),  # F1 blue
        1: np.array([0.15, 0.65, 0.50]),  # F2 teal
        2: np.array([0.90, 0.67, 0.14]),  # F3 gold
    }
    quads = []
    qcolors = []
    light_dir = light_dir / np.linalg.norm(light_dir)

    for p in plist:
        Xg = p["X_grid"] - center[None, None, :]
        base = orb_base_rgb[p["fid_orb"]]
        ng = Xg.shape[0]
        for i in range(ng - 1):
            for j in range(ng - 1):
                p00 = Xg[i, j]
                p10 = Xg[i + 1, j]
                p11 = Xg[i + 1, j + 1]
                p01 = Xg[i, j + 1]
                quad = [p00, p10, p11, p01]
                qctr = 0.25 * (p00 + p10 + p11 + p01)
                nrm = np.cross(p10 - p00, p01 - p00)
                nl = np.linalg.norm(nrm)
                if nl > 1e-12:
                    nrm = nrm / nl
                    if np.dot(nrm, qctr) < 0:
                        nrm = -nrm
                shade = 0.62 + 0.36 * max(0.0, float(np.dot(nrm, light_dir)))
                rgb = np.clip(base * shade, 0.0, 1.0)
                quads.append(quad)
                qcolors.append((rgb[0], rgb[1], rgb[2], 0.92))

    coll = Poly3DCollection(quads, facecolors=qcolors, edgecolors="none", linewidths=0.0)
    ax.add_collection3d(coll)

    v_pts = []
    for p in plist:
        for Xe in p["edges"]:
            Xec = Xe - center[None, :]
            ax.plot(Xec[:, 0], Xec[:, 1], Xec[:, 2], color="#14181c", lw=1.2, zorder=10)
        for vk in p["k4_corners"]:
            v_pts.append(vk - center)

    uniq_v = []
    for v in v_pts:
        if not any(np.linalg.norm(v - u) < 3e-3 for u in uniq_v):
            uniq_v.append(v)
    assert len(uniq_v) == expected_n_verts, f"Expected {expected_n_verts} K_4 vertices, got {len(uniq_v)}"
    uv_arr = np.array(uniq_v)
    ax.scatter(uv_arr[:, 0], uv_arr[:, 1], uv_arr[:, 2], s=22, color="#111111",
               edgecolors="#ffffff", linewidths=0.5, depthshade=False, zorder=15)

    lim = 0.66
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax.set_box_aspect((1.0, 1.0, 1.0))
    ax.view_init(elev=22, azim=34)
    ax.set_axis_off()


def make_fig1() -> None:
    """
    Figure 1 (2-row print-sized layout, 8.5 in wide):
      Top row: (a) 3D Curved Z_12 Chamber and (b) 3D Curved Z_14 Chamber
      Bottom row: (c) Projected Reference Curved Polygons (F_1, F_2, F_3) with Certified Corner Angles.
    """
    ssot = json.loads(SSOT_JSON.read_text(encoding="utf-8"))["constants"]
    patches, _ = eval_patch_regular_grids(n_grid=13)
    cell_patches = stamp_lifted_cells(patches)

    fig = plt.figure(figsize=(8.5, 7.20))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.02, 1.00], wspace=0.08, hspace=0.40)

    light_dir = np.array([0.45, -0.35, 0.82])
    dp_lo10 = ssot["PubConstDpStarLoTen"]["value_tex"]
    dp_hi10 = ssot["PubConstDpStarHiTen"]["value_tex"]
    sc_lo10 = ssot["PubConstScellLoTen"]["value_tex"]
    sc_hi10 = ssot["PubConstScellHiTen"]["value_tex"]

    # Panel (a): 3D Curved Z12 Pyritohedron (cell 0, 20 exact K_4 vertices)
    ax1 = fig.add_subplot(gs[0, 0], projection="3d")
    render_3d_cell(ax1, cell_patches[0], G20B.CELL_CENTERS[0], light_dir, expected_n_verts=20)
    ax1.set_title(
        rf"(a) Curved $Z_{{12}}$ Chamber ($\widetilde{{C}}_0^*$)" + "\n"
        rf"$12\times F_1^*$, $\mathrm{{diam}} \leq {ssot['PubConstDiamZTwelveHi']['value_tex']}$",
        pad=2, fontsize=11.0,
    )
    ax1.text2D(
        0.50, -0.01,
        rf"$\mathcal{{L}}^3(\widetilde{{C}}_0^*) = 1$, $\Delta p^* \in [{dp_lo10}, {dp_hi10}]$" + "\n"
        r"$20$ $K_4$ vertices ($12\times\mathrm{24k},\, 8\times\mathrm{16i}$)",
        transform=ax1.transAxes, ha="center", va="top", fontsize=9.4,
        bbox=dict(boxstyle="round,pad=0.28", fc="#f4f8fc", ec=C_F1, lw=0.75),
    )

    # Panel (b): 3D Curved Z14 Tetrakaidecahedron (cell 2, 24 exact K_4 vertices)
    ax2 = fig.add_subplot(gs[0, 1], projection="3d")
    render_3d_cell(ax2, cell_patches[2], G20B.CELL_CENTERS[2], light_dir, expected_n_verts=24)
    ax2.set_title(
        rf"(b) Curved $Z_{{14}}$ Chamber ($\widetilde{{C}}_2^*$)" + "\n"
        rf"$4\,F_1^* + 8\,F_2^* + 2\,F_3^*$, $\mathrm{{diam}} \leq {ssot['PubConstDiamZFourteenHi']['value_tex']}$",
        pad=2, fontsize=11.0,
    )
    ax2.text2D(
        0.50, -0.01,
        rf"$\mathcal{{L}}^3(\widetilde{{C}}_2^*) = 1$, $S_{{\mathrm{{cell}}}}^* \in [{sc_lo10}, {sc_hi10}]$" + "\n"
        r"$24$ $K_4$ vertices ($12\times\mathrm{24k},\, 8\times\mathrm{16i},\, 4\times\mathrm{6d}$)",
        transform=ax2.transAxes, ha="center", va="top", fontsize=9.4,
        bbox=dict(boxstyle="round,pad=0.28", fc="#f3faf7", ec=C_F2, lw=0.75),
    )

    # Panel (c): Full-width 2D planar projected polygons Omega_{F1}, Omega_{F2}, Omega_{F3}
    ax3 = fig.add_subplot(gs[1, :])

    def group_one_full_face(fid_orb: int, expected_patches: int):
        src = cell_patches[0] if fid_orb == 0 else cell_patches[2]
        cand = [p for p in src if p["fid_orb"] == fid_orb]
        groups: list[list[dict]] = []
        for p in cand:
            Xg = p["X_grid"]
            m = Xg.shape[0] // 2
            nrm = np.cross(Xg[m + 1, m] - Xg[m, m], Xg[m, m + 1] - Xg[m, m])
            nrm = nrm / np.linalg.norm(nrm)
            placed = False
            for g in groups:
                Xg0 = g[0]["X_grid"]
                n0 = np.cross(Xg0[m + 1, m] - Xg0[m, m], Xg0[m, m + 1] - Xg0[m, m])
                n0 = n0 / np.linalg.norm(n0)
                c_diff = np.mean(Xg.reshape(-1, 3), axis=0) - np.mean(Xg0.reshape(-1, 3), axis=0)
                if abs(abs(np.dot(nrm, n0)) - 1.0) < 0.15 and np.linalg.norm(c_diff) < 0.65:
                    g.append(p)
                    placed = True
                    break
            if not placed:
                groups.append([p])
        for g in groups:
            if len(g) == expected_patches:
                return g
        raise RuntimeError(f"Could not group full face for orbit {fid_orb}")

    g_f1 = group_one_full_face(0, 2)
    g_f2 = group_one_full_face(1, 2)
    g_f3 = group_one_full_face(2, 4)

    offsets = [(-1.35, 0.30), (0.00, 0.30), (1.38, 0.30)]
    om_min_ssot = ssot["PubConstMinOmegaDegLo"]["value_tex"]
    om_max2_ssot = ssot["PubConstMaxOmegaDegTwoHi"]["value_tex"]
    face_specs = [
        (g_f1, 5, C_F1, "#dbeafe", offsets[0], r"$\Omega_{F_1}$ ($24$ faces)",
         r"$2H = \Delta p^*$", rf"$\omega \leq {om_max2_ssot}^\circ$"),
        (g_f2, 5, C_F2, "#d1fae5", offsets[1], r"$\Omega_{F_2}$ ($24$ faces)",
         r"$2H = 0$", rf"$\omega \in [{om_min_ssot}^\circ, 109.48^\circ]$"),
        (g_f3, 6, C_F3, "#fef3c7", offsets[2], r"$\Omega_{F_3}$ ($6$ faces)",
         r"$A_{F_3} \equiv 0$", r"$\omega \approx 109.47^\circ$"),
    ]

    for grp, exp_nc, col_edge, col_fill, (ox, oy), lbl_top, lbl_mid, lbl_bot in face_specs:
        all_pts = np.vstack([p["X_grid"].reshape(-1, 3) for p in grp])
        ctr = np.mean(all_pts, axis=0)
        _, _, vt = np.linalg.svd(all_pts - ctr[None, :], full_matrices=False)
        e1, e2 = vt[0], vt[1]
        quads_2d = []
        v2d = []
        for p in grp:
            Xg = p["X_grid"]
            ng = Xg.shape[0]
            U = np.sum((Xg - ctr[None, None, :]) * e1[None, None, :], axis=2) + ox
            V = np.sum((Xg - ctr[None, None, :]) * e2[None, None, :], axis=2) + oy
            for i in range(ng - 1):
                for j in range(ng - 1):
                    quads_2d.append([(U[i, j], V[i, j]), (U[i + 1, j], V[i + 1, j]),
                                     (U[i + 1, j + 1], V[i + 1, j + 1]), (U[i, j + 1], V[i, j + 1])])
            for Xe in p["edges"]:
                ue = np.sum((Xe - ctr[None, :]) * e1[None, :], axis=1) + ox
                ve = np.sum((Xe - ctr[None, :]) * e2[None, :], axis=1) + oy
                ax3.plot(ue, ve, color=col_edge, lw=1.65, zorder=5)
            for vk in p["k4_corners"]:
                uk = float(np.dot(vk - ctr, e1)) + ox
                vk2 = float(np.dot(vk - ctr, e2)) + oy
                v2d.append(np.array([uk, vk2]))

        pc = PolyCollection(quads_2d, facecolors=col_fill, edgecolors="none", alpha=0.88, zorder=2)
        ax3.add_collection(pc)

        uniq_c = []
        for v in v2d:
            if not any(np.linalg.norm(v - u) < 1e-2 for u in uniq_c):
                uniq_c.append(v)
        assert len(uniq_c) == exp_nc, f"Expected {exp_nc} corners, got {len(uniq_c)}"
        for vc in uniq_c:
            circ = mpatches.Circle(vc, radius=0.060, facecolor="none", edgecolor=C_RED,
                                   linestyle="--", linewidth=0.95, zorder=6)
            ax3.add_patch(circ)
            ax3.scatter([vc[0]], [vc[1]], s=20, color=C_DARK, zorder=7)

        ax3.text(ox, oy + 0.59, lbl_top, ha="center", va="bottom", fontsize=10.6, fontweight="bold", color=C_DARK)
        ax3.text(ox, oy, lbl_mid, ha="center", va="center", fontsize=10.2, color=C_DARK,
                 bbox=dict(boxstyle="round,pad=0.20", fc="#ffffff", ec="none", alpha=0.88))
        ax3.text(ox, oy - 0.56, lbl_bot, ha="center", va="top", fontsize=9.9, color=C_DARK)

    om_max_ssot = ssot["PubConstMaxOmegaDegHi"]["value_tex"]
    alpha_max_ssot = ssot["PubConstAlphaMaxLo"]["value_tex"]
    dvf_ssot = ssot["PubConstDVfNonincLo"]["value_tex"]
    dve_ssot = ssot["PubConstDVeNonincLo"]["value_tex"]

    cbox = (
        rf"Certified corner angles: $\omega_{{f,v^*}} \in [{om_min_ssot}^\circ,\, {om_max_ssot}^\circ] < 120^\circ$;  "
        + f"H\u00f6lder ceiling: $\\alpha_{{\\max}} \\geq {alpha_max_ssot} > 1/2$\n"
        + rf"Red dashed disks $B_{{4r_0}}(y_{{v^*}})$: $4r_0 = 0.060 \ll {dvf_ssot} \leq d_{{\mathrm{{vf,noninc}}}}$, ${dve_ssot} \leq d_{{\mathrm{{ve,noninc}}}}$"
    )
    ax3.text(0.50, 0.00, cbox, transform=ax3.transAxes, ha="center", va="bottom", fontsize=9.8,
             bbox=dict(boxstyle="round,pad=0.30", fc="#fffaf5", ec=C_GRAY, lw=0.75))

    ax3.set_xlim(-2.05, 2.08)
    ax3.set_ylim(-0.98, 1.10)
    ax3.set_aspect("equal")
    ax3.set_axis_off()
    ax3.set_title(
        r"(c) Projected Reference Domains $\Omega_f \subset P_f$: Certified Corner Angles & $B_{4r_0}$ Isolation",
        pad=4, fontsize=11.2,
    )

    save_fig(fig, "fig1_a15_geometry")


def make_fig2() -> None:
    """
    Figure 2 (2-row print-sized layout, 8.6 in wide):
      Top full-width Panel (a): Diagnostic FP Shifted-Pencil Spectrum (Non-Certifying)
      Bottom-left Panel (b): Certified Bounds — Congruence-Gershgorin Inertia on B = R^T A R
      Bottom-right Panel (c): Certified Bounds — Explicit Coupled-H^1 Coercivity Interpolation
    """
    ssot = json.loads(SSOT_JSON.read_text(encoding="utf-8"))["constants"]
    c20b = json.loads((RESULTS_DIR / "S21_gate20b_theorem20b_certificate.json").read_text(encoding="utf-8"))
    stab = c20b["stability_certification"]
    s8 = c20b["s8_h1_coercivity_and_continuity"]
    blocks = stab["blocks"]

    order = ["+++;+", "+++;-", "++-;+", "++-;-", "--+;+", "--+;-", "---;+", "---;-"]
    x_lbls = [
        "(+++;+)\n1x, v=2",
        "(+++;-)\n1x, v=2",
        "(++-;+)\n3x, T1u",
        "(++-;-)\n3x, v=1",
        "(--+;+)\n3x, v=0",
        "(--+;-)\n3x, v=0",
        "(---;+)\n1x, v=0",
        "(---;-)\n1x, v=0",
    ]

    fig = plt.figure(figsize=(8.6, 7.95))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.96, 1.02], hspace=0.80, wspace=0.30)
    ax1 = fig.add_subplot(gs[0, :])
    ax2 = fig.add_subplot(gs[1, 0])
    ax3 = fig.add_subplot(gs[1, 1])

    # --- Panel (a): Diagnostic FP Shifted-Pencil Spectrum (Non-Certifying) ---
    x = np.arange(len(order))
    ax1.axhline(0.0, color=C_RED, linestyle="--", linewidth=1.15, zorder=2,
                label=r"Zero line ($\lambda_h$ shift; $\mu_{\mathrm{cert}} \geq 2$)")

    for idx, k in enumerate(order):
        ev4 = blocks[k]["evals_fp_lowest4"]
        for m_idx, val in enumerate(ev4):
            val_m = val * 1e3
            if val < 0:
                ax1.scatter([idx], [val_m], marker="*", s=160, color=C_RED, edgecolors="#111111",
                            linewidths=0.7, zorder=6)
            elif k == "++-;+" and m_idx == 1:
                ax1.scatter([idx], [val_m], marker="D", s=65, color=C_ORANGE, edgecolors="#111111",
                            linewidths=0.7, zorder=6)
            else:
                ax1.scatter([idx], [val_m], marker="o", s=36,
                            color=C_F1 if m_idx == 0 else "#93c5fd",
                            edgecolors="#1e3a8a", linewidths=0.6, zorder=4)

    fp_eig2_tex = ssot["PubConstThinBlockFpEigTwoDiag"]["value_tex"]
    lam_h_thin = ssot["PubConstThinBlockLamHHi"]["value_tex"]
    fp_eig2_val_m = blocks["++-;+"]["evals_fp_lowest4"][1] * 1e3
    fp_eig1_val_m = blocks["++-;+"]["evals_fp_lowest4"][0] * 1e3

    ax1.scatter([], [], marker="*", s=140, color=C_RED, edgecolors="#111111", lw=0.65,
                label=r"$T_{1u}$ nullspace ($3$ neg.)")
    ax1.scatter([], [], marker="D", s=58, color=C_ORANGE, edgecolors="#111111", lw=0.65,
                label=rf"2nd FP mode $+{fp_eig2_tex}$")
    ax1.scatter([], [], marker="o", s=36, color=C_F1, edgecolors="#1e3a8a", lw=0.6,
                label=r"Higher FP modes ($> 0$)")

    ax1.annotate(
        r"$T_{1u}$ translations ($\lambda_1{=}\lambda_2{=}\lambda_3{=}0$)",
        xy=(2.0, fp_eig1_val_m), xytext=(2.75, -1.12),
        fontsize=9.8, color=C_RED, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.0),
    )
    ax1.annotate(
        rf"2nd shifted-pencil mode $+{fp_eig2_tex}$" + "\n"
        rf"$\lambda_h \leq {lam_h_thin}$ (FP diagnostic)",
        xy=(2.0, fp_eig2_val_m), xytext=(1.18, 4.12),
        fontsize=9.6, color="#8c2d04",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff3e6", ec=C_ORANGE, lw=0.75),
        arrowprops=dict(
            arrowstyle="->", color=C_ORANGE, lw=0.95,
            connectionstyle="arc3,rad=-0.24", shrinkB=5,
        ),
    )

    ax1.set_xticks(x)
    ax1.set_xticklabels(x_lbls, fontsize=9.7)
    ax1.set_ylabel(r"Diagnostic $\mu_j(A_{\mathrm{mid}}(\lambda_h))$ ($\times 10^{-3}$)")
    ax1.set_xlabel(r"$D_{4h}$ symmetry block ($C_3$ multiplicity, active volume rank; $93{,}056$ coupled CR DOFs)")
    ax1.set_xlim(-0.55, 7.55)
    ax1.set_ylim(-1.45, 5.85)
    ax1.grid(True, zorder=0)
    ax1.legend(
        loc="lower center", bbox_to_anchor=(0.50, 1.02), ncol=2,
        frameon=True, framealpha=0.95, fontsize=9.5, columnspacing=1.2, handletextpad=0.45,
    )
    ax1.set_title(r"(a) Diagnostic FP Shifted-Pencil Spectrum (Non-Certifying)", y=1.30, fontsize=11.4)

    # --- Panel (b): Certified Bounds — FE_UPWARD Congruence-Gershgorin Inertia ---
    gaps = [blocks[k]["gershgorin_min_gap"] for k in order]
    rads = [blocks[k]["gershgorin_max_rad"] for k in order]
    max_rad_all_ceil = math.ceil(max(rads) * 1e10) / 1e2  # in units of 10^{-8}
    ratio_thin_floor = math.floor((gaps[2] / rads[2]) / 1e6) / 100.0  # in units of 10^8

    w = 0.37
    ax2.bar(x - w / 2, gaps, width=w, color=C_F2, edgecolor="#111111", lw=0.6,
            label=rf"Min gap $\geq {ssot['PubConstMinGershGapAllLo']['value_tex']}$", zorder=3)
    ax2.bar(x + w / 2, rads, width=w, color=C_ORANGE, edgecolor="#111111", lw=0.6,
            label=rf"Max rad $\leq {max_rad_all_ceil:.2f}\times 10^{{-8}}$", zorder=3)

    ax2.set_yscale("log")
    ax2.set_ylim(1e-10, 8e5)
    ax2.set_yticks([1e-9, 1e-6, 1e-3, 1e0, 1e3])
    ax2.set_xticks(x)
    ax2.set_xticklabels(order, rotation=32, ha="right", fontsize=9.4)
    ax2.set_ylabel(r"Congruence scale on $B = R^\top\tilde{A}R$")
    ax2.set_xlabel(r"$D_{4h}$ block ($0$ ambiguous pivots)")
    ax2.grid(axis="y", zorder=0)
    ax2.legend(
        loc="lower center", bbox_to_anchor=(0.50, 1.02), ncol=1,
        frameon=True, framealpha=0.95, fontsize=9.3, handletextpad=0.45,
    )

    rad_thin_ssot = ssot["PubConstThinBlockMaxRadSciHi"]["value_tex"]
    lam4_ssot = ssot["PubConstLambdaFourLo"]["value_tex"]
    ax2.annotate(
        rf"Algebraic inertia, block $(++{{-}};+)$:" + "\n"
        rf"$\mathrm{{rad}} \leq {rad_thin_ssot}$, $\mathrm{{gap}}/\mathrm{{rad}} > {ratio_thin_floor:.2f}{{\times}}10^8$" + "\n"
        rf"$\Rightarrow$ continuum $\lambda_4 \geq {lam4_ssot}$",
        xy=(2 + w / 2, rads[2]), xytext=(0.15, 18.0),
        fontsize=9.1, color="#1f2428",
        bbox=dict(boxstyle="round,pad=0.24", fc="#f7fafc", ec=C_F2, lw=0.75),
        arrowprops=dict(
            arrowstyle="->", color=C_ORANGE, lw=0.95,
            connectionstyle="arc3,rad=0.0", relpos=(0.365, 0.0),
        ),
    )
    ax2.set_title(r"(b) Certified Bounds: Gershgorin Inertia", y=1.27, fontsize=11.3)

    # --- Panel (c): Certified Bounds — Explicit Coupled-H^1 Coercivity ---
    alpha_G = s8["alpha_G_lb"]
    C_G = s8["C_G_ub"]
    mu_cert = s8["lambda_4_lb"]
    theta_star = mu_cert / (mu_cert + C_G + alpha_G)
    c0_ssot = ssot["PubConstCZeroLo"]["value_tex"]
    cnl_ssot = ssot["PubConstCNlLo"]["value_tex"]
    mq_ssot = ssot["PubConstMQHi"]["value_tex"]

    th = np.linspace(0.0, 0.076, 400)
    c_grad = th * alpha_G
    c_mass = (1.0 - th) * mu_cert - th * C_G
    c_min = np.minimum(c_grad, c_mass)

    ax3.fill_between(th, 0.0, np.maximum(0.0, c_min), color="#dbeafe", alpha=0.75, zorder=2)
    ax3.plot(th, c_grad, color=C_F1, lw=1.6, ls="--", label=r"$\theta\,\alpha_G$ (grad.)", zorder=3)
    ax3.plot(th, c_mass, color=C_F2, lw=1.6, ls="-.", label=r"$(1{-}\theta)\lambda_4 - \theta C_G$", zorder=3)
    ax3.plot(th, np.maximum(0.0, c_min), color=C_DARK, lw=1.9, label=r"$\min(\text{grad},\,\text{mass})$", zorder=4)
    ax3.scatter([theta_star], [float(c0_ssot)], s=65, color=C_RED, edgecolors="#111111", lw=0.75, zorder=6)

    ax3.annotate(
        rf"$\theta^* \approx {theta_star:.5f}$" + "\n"
        rf"$c_0 \geq {c0_ssot}$" + "\n"
        rf"$c_{{\mathrm{{nl}}}} = c_0/4 \geq {cnl_ssot}$" + "\n"
        rf"$M_Q \leq {mq_ssot}$",
        xy=(theta_star, float(c0_ssot)), xytext=(0.003, 0.0235),
        fontsize=9.3, color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.24", fc="#fff5f5", ec=C_RED, lw=0.75),
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.0, connectionstyle="arc3,rad=-0.12"),
    )

    ax3.set_xlim(0.0, 0.076)
    ax3.set_ylim(0.0, 0.048)
    ax3.set_xlabel(r"Convex weight $\theta \in [0, 1]$")
    ax3.set_ylabel(r"Coupled-$H^1(\Sigma^*)$ constant")
    ax3.grid(True, zorder=0)
    ax3.legend(
        loc="lower center", bbox_to_anchor=(0.50, 1.02), ncol=2,
        frameon=True, framealpha=0.95, fontsize=8.9, handlelength=1.4, columnspacing=0.7, handletextpad=0.35,
    )
    ax3.set_title(r"(c) Certified Bounds: $H^1$ Coercivity", y=1.27, fontsize=11.3)

    save_fig(fig, "fig2_spectral_coercivity")


def make_fig3() -> None:
    """
    Figure 3 (Print-sized 8.6 in wide, zero empty half-column, clean label separation):
      Left panel (a): Stratified Curved-K_4 Annular Gauge, Chord Slice & Certified Coercivity Bounds
      Right panels (b)-(c): Non-Certifying Floating-Point Corroboration (10 Intact-T^3 Families)
    """
    ssot = json.loads(SSOT_JSON.read_text(encoding="utf-8"))["constants"]
    s22 = json.loads((RESULTS_DIR / "S22_stage1_certificate.json").read_text(encoding="utf-8"))
    fams = s22["gate_s22_d_intact_T3_nonlinear_crosscheck"]["families"]

    fig = plt.figure(figsize=(8.6, 6.45))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.08, 1.02], height_ratios=[1.0, 1.0], wspace=0.28, hspace=0.34)

    # --- Left Panel (spans both rows, aspect matched to fill full column height) ---
    axL = fig.add_subplot(gs[:, 0])

    omega = math.radians(109.5)
    th_mid = 0.5 * math.pi
    th_lo = th_mid - 0.5 * omega
    th_hi = th_mid + 0.5 * omega

    R_dom = 0.90
    s_arc = np.linspace(0.0, R_dom, 80)
    edge_r = np.column_stack([s_arc * math.cos(th_lo) + 0.042 * (s_arc ** 1.644),
                              s_arc * math.sin(th_lo) - 0.022 * (s_arc ** 1.644)])
    edge_l = np.column_stack([s_arc * math.cos(th_hi) - 0.042 * (s_arc ** 1.644),
                              s_arc * math.sin(th_hi) - 0.022 * (s_arc ** 1.644)])
    th_top = np.linspace(th_lo, th_hi, 60)
    top_arc = np.column_stack([
        (R_dom + 0.035 * np.sin(np.pi * (th_top - th_lo) / omega)) * np.cos(th_top),
        (R_dom + 0.035 * np.sin(np.pi * (th_top - th_lo) / omega)) * np.sin(th_top),
    ])
    top_arc[0] = edge_r[-1]
    top_arc[-1] = edge_l[-1]

    poly_pts = np.vstack([edge_r, top_arc[1:-1], edge_l[::-1]])
    axL.add_patch(mpatches.Polygon(poly_pts, closed=True, facecolor="#f0f7ff", edgecolor="none", zorder=1))

    r_ann_in, r_ann_out = 0.17, 0.37
    r_cut, r_two_r0 = 0.50, 0.65
    th_sec = np.linspace(th_lo + 0.015, th_hi - 0.015, 90)

    ann_pts = np.vstack([
        np.column_stack([r_ann_out * np.cos(th_sec), r_ann_out * np.sin(th_sec)]),
        np.column_stack([r_ann_in * np.cos(th_sec[::-1]), r_ann_in * np.sin(th_sec[::-1])]),
    ])
    axL.add_patch(mpatches.Polygon(ann_pts, closed=True, facecolor="#fed7aa", edgecolor=C_ORANGE,
                                   lw=1.05, alpha=0.76, zorder=2))

    for rad, col, ls in [(r_cut, C_RED, "--"), (r_two_r0, C_PURPLE, ":")]:
        axL.plot(rad * np.cos(th_sec), rad * np.sin(th_sec), color=col, ls=ls, lw=1.3, zorder=3)

    axL.plot(edge_r[:, 0], edge_r[:, 1], color=C_F1, lw=2.1, zorder=5,
             label=r"Reference arcs $\Pi_{P_f}(e_\pm^*)$")
    axL.plot(edge_l[:, 0], edge_l[:, 1], color=C_F1, lw=2.1, zorder=5)
    axL.plot(top_arc[:, 0], top_arc[:, 1], color=C_GRAY, lw=1.05, ls="-.", zorder=3)

    shift_v = np.array([0.075, 0.055])
    comp_r = edge_r + shift_v[None, :] + np.column_stack([-0.022 * np.sin(3.0 * s_arc), 0.060 * s_arc])
    comp_l = edge_l + shift_v[None, :] + np.column_stack([-0.025 * np.sin(3.2 * s_arc), 0.03 * s_arc])
    axL.plot(comp_r[:, 0], comp_r[:, 1], color=C_F2, lw=1.75, ls="--", zorder=5,
             label=r"Competitor $\partial\Omega_f(\Sigma)$ ($C^{1,\alpha}$)")
    axL.plot(comp_l[:, 0], comp_l[:, 1], color=C_F2, lw=1.75, ls="--", zorder=5)

    axL.scatter([0.0], [0.0], s=50, color=C_DARK, zorder=8)
    axL.scatter([shift_v[0]], [shift_v[1]], s=50, color=C_F2, edgecolors=C_DARK, lw=0.75, zorder=8)
    axL.annotate("", xy=shift_v, xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.35))
    axL.text(-0.03, -0.09, r"$y_{v^*}$", ha="right", va="top", fontsize=10.0, fontweight="bold")
    axL.text(0.06, -0.11, r"$y_v = y_{v^*} + \Pi_{P_f}\mathbf{W}(v^*)$",
             ha="left", va="top", fontsize=9.2, color="#0d5c46", fontweight="bold")

    idx_ch = 66
    pt_ref = edge_r[idx_ch]
    u_e = edge_r[-1] / np.linalg.norm(edge_r[-1])
    n_ch = np.array([-u_e[1], u_e[0]])
    proj_vals = comp_r @ u_e
    pt_comp = np.array([
        np.interp(float(pt_ref @ u_e), proj_vals, comp_r[:, 0]),
        np.interp(float(pt_ref @ u_e), proj_vals, comp_r[:, 1]),
    ])
    ch_seg = np.vstack([pt_ref - 0.095 * n_ch, pt_comp + 0.090 * n_ch])
    axL.plot(ch_seg[:, 0], ch_seg[:, 1], color=C_DARK, lw=1.15, ls=":", zorder=6)
    axL.annotate(
        "", xy=pt_comp, xytext=pt_ref,
        arrowprops=dict(arrowstyle="->", color=C_DARK, lw=1.0, mutation_scale=8.0, shrinkA=2.5, shrinkB=2.5),
        zorder=7,
    )
    axL.scatter([pt_ref[0], pt_comp[0]], [pt_ref[1], pt_comp[1]], s=18, color=C_DARK, zorder=8)

    # Orange A_r(v^*) callout placed cleanly in exterior lower-left open space, well away from green competitor curve!
    pt_ann = np.array([0.27 * math.cos(th_mid + 0.42), 0.27 * math.sin(th_mid + 0.42)])
    axL.annotate(
        r"$A_r(v^*)$ (kernel $\tilde{\eta}$)",
        xy=pt_ann, xytext=(-1.28, -0.14),
        ha="left", va="center", fontsize=9.0, color="#7c2d12", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.20", fc="#fff7ed", ec=C_ORANGE, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=0.95, connectionstyle="arc3,rad=-0.10"),
    )

    pt_r0 = np.array([r_cut * math.cos(th_mid + 0.52), r_cut * math.sin(th_mid + 0.52)])
    axL.annotate(
        r"$B_{r_0}(v^*)$ ($\mathbf{W}_{v^*}$)",
        xy=pt_r0, xytext=(-1.28, 0.16),
        ha="left", va="center", fontsize=9.0, color=C_RED, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.20", fc="#fff5f5", ec=C_RED, lw=0.65),
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.9, connectionstyle="arc3,rad=-0.10"),
    )

    pt_2r0 = np.array([r_two_r0 * math.cos(th_mid + 0.50), r_two_r0 * math.sin(th_mid + 0.50)])
    axL.annotate(
        r"$B_{2r_0}(v^*)$ ($0.030$)",
        xy=pt_2r0, xytext=(-1.28, 0.86),
        ha="left", va="center", fontsize=9.0, color=C_PURPLE, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.20", fc="#faf5ff", ec=C_PURPLE, lw=0.65),
        arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=0.9, connectionstyle="arc3,rad=0.10"),
    )

    cedge_ssot = ssot["PubConstCEdgeLo"]["value_tex"]
    c0_ssot = ssot["PubConstCZeroLo"]["value_tex"]
    cnl_ssot = ssot["PubConstCNlLo"]["value_tex"]
    mq_ssot = ssot["PubConstMQHi"]["value_tex"]

    axL.text(0.20, 1.24,
             r"Interior $\Omega_f$: $\Delta_y \Psi_{P_f} = 0$" + "\n"
             r"$\Psi_{\mathbf{n}_f}(y) = u_f(y + \Psi_{P_f}(y)) - u_f^*(y)$",
             ha="center", va="center", fontsize=9.0,
             bbox=dict(boxstyle="round,pad=0.22", fc="#ffffff", ec=C_GRAY, lw=0.75), zorder=9)

    axL.annotate(
        r"Chord slice" + "\n" + r"($\tau_{e^*}\!\cdot\!\mathbf{u}_e \geq " + cedge_ssot[:6] + r"$)",
        xy=pt_ref - 0.055 * n_ch, xytext=(0.45, 0.18),
        ha="left", va="top", fontsize=8.9,
        bbox=dict(boxstyle="round,pad=0.19", fc="#ffffff", ec=C_F1, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_DARK, lw=0.9, connectionstyle="arc3,rad=0.12", shrinkB=3.0),
    )

    # Certified coercivity bounds card strictly below the 2-line arc legend!
    axL.text(
        -0.02, -1.11,
        r"$\mathbf{Certified\ coercivity\ bounds:}$" + "\n"
        rf"$c_0 \geq {c0_ssot}$,  $M_Q \leq {mq_ssot}$" + "\n"
        rf"$\Delta\mathcal{{A}} \geq c_{{\mathrm{{nl}}}}\|\varphi_\Psi\|_{{H^1}}^2$,  $c_{{\mathrm{{nl}}}} = c_0/4 \geq {cnl_ssot}$",
        ha="center", va="center", fontsize=9.2, color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.28", fc="#f8fafc", ec=C_F1, lw=0.8),
    )

    axL.set_xlim(-1.31, 1.25)
    axL.set_ylim(-1.31, 1.40)
    axL.set_aspect("equal")
    axL.set_axis_off()
    axL.legend(loc="upper center", bbox_to_anchor=(0.50, 0.36), ncol=1,
               frameon=True, framealpha=0.96, fontsize=9.2)
    axL.set_title(r"(a) Stratified $K_4$ Annular Gauge & Slice", pad=9, fontsize=11.3)

    # --- Right Panels (b) & (c): Non-Certifying Floating-Point Corroboration ---
    axR1 = fig.add_subplot(gs[0, 1])
    axR2 = fig.add_subplot(gs[1, 1], sharex=axR1)

    fam_order = [
        ("block_+++;+", r"$D_{4h}\ (+++;+)$", C_F1, "o", "-"),
        ("block_+++;-", r"$D_{4h}\ (+++;-)$", "#3b82f6", "s", "-"),
        ("block_++-;+", r"$D_{4h}\ (++-;+)$", C_ORANGE, "D", "-"),
        ("block_++-;-", r"$D_{4h}\ (++-;-)$", "#eab308", "^", "-"),
        ("block_--+;+", r"$D_{4h}\ (--+:+)$".replace(":", ";"), C_F2, "v", "-"),
        ("block_--+;-", r"$D_{4h}\ (--+:-)$".replace(":", ";"), "#14b8a6", "<", "-"),
        ("block_---;+", r"$D_{4h}\ (---;+)$", C_PURPLE, ">", "-"),
        ("block_---;-", r"$D_{4h}\ (---;-)$", "#a855f7", "p", "-"),
        ("generic_nonsym_vertex_moving", r"Non-sym. ($46$ $K_4$)", C_DARK, "*", "--"),
        ("orbit_16i_c3_breaking_r_nu2", r"Orbit $\mathrm{16i}$ $r^{\nu_2} \notin C^2$", C_RED, "X", "-."),
    ]

    slopes = []
    for key, lbl, col, mk, ls in fam_order:
        fd = fams[key]
        eps = np.array(fd["eps_grid"], dtype=float)
        dA = np.array(fd["area_excess_dA"], dtype=float)
        rem = np.array(fd["abs_cubic_remainder"], dtype=float)
        slopes.append(fd["cubic_remainder_log_slope"])
        lw = 1.65 if key in ("generic_nonsym_vertex_moving", "orbit_16i_c3_breaking_r_nu2") else 1.1
        ms = 5.6 if mk in ("*", "X") else 4.2
        axR1.loglog(eps, dA, color=col, marker=mk, ls=ls, lw=lw, markersize=ms, alpha=0.92)
        axR2.loglog(eps, rem, color=col, marker=mk, ls=ls, lw=lw, markersize=ms, label=lbl, alpha=0.92)

    eps_ref = np.array([1.25e-4, 1.0e-3])
    axR1.loglog(eps_ref, 3.0 * (eps_ref ** 2), color="#111111", ls=":", lw=1.3,
                label=r"Slope $\propto \varepsilon^2$")
    axR2.loglog(eps_ref, 0.35 * (eps_ref ** 3), color="#111111", ls=":", lw=1.3,
                label=r"Slope $\propto \varepsilon^3$")

    axR1.set_ylabel(r"Area excess $\Delta\mathcal{A}(\varepsilon)$")
    axR1.set_title(r"(b) Area Excess (Non-Certifying FP)", pad=5, fontsize=11.1)
    axR1.grid(True, which="both", zorder=0)
    axR1.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=9.4)
    axR1.text(
        0.04, 0.93,
        r"$10/10$ families: $\Delta\mathcal{A}(\varepsilon) > 0$" + "\n"
        r"(non-certifying FP corroboration)",
        transform=axR1.transAxes, ha="left", va="top", fontsize=9.3,
        bbox=dict(boxstyle="round,pad=0.22", fc="#f3faf7", ec=C_F2, lw=0.7),
    )
    plt.setp(axR1.get_xticklabels(), visible=False)

    axR2.set_xlabel(r"Perturbation amplitude $\varepsilon$")
    axR2.set_ylabel(r"$|\Delta\mathcal{A} - \frac{1}{2}\varepsilon^2 Q_{\Sigma^*}|$")
    axR2.set_title(r"(c) Cubic Remainder (Non-Certifying FP)", pad=5, fontsize=11.1)
    axR2.xaxis.set_major_locator(FixedLocator([1.25e-4, 2.5e-4, 5.0e-4, 1.0e-3]))
    axR2.xaxis.set_major_formatter(FixedFormatter([
        r"$1.25{\times}10^{-4}$", r"$2.5{\times}10^{-4}$", r"$5{\times}10^{-4}$", r"$10^{-3}$"
    ]))
    axR2.xaxis.set_minor_formatter(NullFormatter())
    axR2.tick_params(axis="x", labelsize=9.1)
    axR2.set_ylim(4.5e-13, 1.55e-7)
    axR2.grid(True, which="both", zorder=0)
    slope_min_ssot = ssot["PubConstCubicSlopeMinLo"]["value_tex"]
    slope_max_ssot = ssot["PubConstCubicSlopeMaxHi"]["value_tex"]
    assert float(slope_min_ssot) <= min(slopes) and float(slope_max_ssot) >= max(slopes)
    axR2.text(
        0.035, 0.945,
        rf"Slopes $\in [{slope_min_ssot}, {slope_max_ssot}]$" + "\n"
        r"(non-certifying FP corroboration)",
        transform=axR2.transAxes, ha="left", va="top", fontsize=9.0,
        bbox=dict(boxstyle="round,pad=0.20", fc="#fff8f1", ec=C_ORANGE, lw=0.7),
    )

    handles, labels = axR2.get_legend_handles_labels()
    fig.legend(
        handles, labels,
        loc="upper center", bbox_to_anchor=(0.50, -0.01), ncol=4,
        frameon=True, framealpha=0.96, fontsize=9.3, columnspacing=0.85, handletextpad=0.4,
    )

    save_fig(fig, "fig3_nonlinear_gauge_and_crosscheck")


def make_fig4() -> None:
    """
    Figure 4 (2-row print-sized layout, 8.6 in wide):
      Top-left (a, left): Certified 169-bit chamber star-shapedness & radius intervals [R_min, R_max] < 1
      Top-right (a, right): Certified 27-shift dual spanning-tree Almgren volume-fixing clearances
      Bottom full-width (b): Two-stage variational perimeter-deficit landscape (zero crowding!)
    """
    ssot = json.loads(SSOT_JSON.read_text(encoding="utf-8"))["constants"]
    s23 = json.loads((RESULTS_DIR / "S23_stage2_3_certificate.json").read_text(encoding="utf-8"))
    g1 = s23["check_g1_chamber_star_shapedness_and_radius"]
    g2 = s23["check_g2_dual_spanning_tree_volume_fixing_families"]
    z12 = g1["per_orbit_true_bounds"]["Z12"]
    z14_br = g1["per_orbit_true_bounds"]["Z14"]["per_face_branch"]

    fig = plt.figure(figsize=(8.6, 8.25))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.88, 1.04], wspace=0.34, hspace=0.88)

    # --- Top-Left Panel (a, left): Star-shapedness margins & chamber radii ---
    axA1 = fig.add_subplot(gs[0, 0])

    branches = [
        (r"$Z_{14}: F_3^*$", z14_br["F3_planar_mirror_2faces"]["sigma_generic_pert_lb"],
         z14_br["F3_planar_mirror_2faces"]["R_min_lb"], z14_br["F3_planar_mirror_2faces"]["R_max_ub"],
         C_F3, ssot["PubConstSigmaStarFThreeGenLo"]["value_tex"]),
        (r"$Z_{14}: F_2^{-,*}$", z14_br["F2_minus_C2_antisymmetric_half_8faces"]["sigma_lb"],
         z14_br["F2_minus_C2_antisymmetric_half_8faces"]["R_min_lb"], z14_br["F2_minus_C2_antisymmetric_half_8faces"]["R_max_ub"],
         "#0d9488", ssot["PubConstSigmaStarFTwoMinusLo"]["value_tex"]),
        (r"$Z_{14}: F_2^{+,*}$", z14_br["F2_plus_half_8faces"]["sigma_lb"],
         z14_br["F2_plus_half_8faces"]["R_min_lb"], z14_br["F2_plus_half_8faces"]["R_max_ub"],
         C_F2, ssot["PubConstSigmaStarFTwoPlusLo"]["value_tex"]),
        (r"$Z_{14}: F_1^*$", z14_br["F1_4faces"]["sigma_lb"],
         z14_br["F1_4faces"]["R_min_lb"], z14_br["F1_4faces"]["R_max_ub"],
         "#3b82f6", ssot["PubConstSigmaStarZFourteenFOneLo"]["value_tex"]),
        (r"$Z_{12}: F_1^*$", z12["sigma_star_lb"],
         z12["R_min_lb"], z12["R_max_ub"],
         C_F1, ssot["PubConstSigmaStarZTwelveLo"]["value_tex"]),
    ]

    y_pos = np.arange(len(branches))
    sig_global_ssot = ssot["PubConstSigmaStarLo"]["value_tex"]
    rmin_ssot = ssot["PubConstRChamberMinLo"]["value_tex"]
    rmax_ssot = ssot["PubConstRChamberMaxHi"]["value_tex"]

    axA1.axvline(float(sig_global_ssot), color=C_F1, ls=":", lw=1.15, zorder=2,
                 label=rf"$\sigma_{{\mathrm{{star}}}} \geq {sig_global_ssot[:6]}$")
    axA1.axvline(1.0, color=C_RED, ls="--", lw=1.25, zorder=3,
                 label=r"Torus limit $R = 1$")
    axA1.axvspan(float(rmin_ssot), float(rmax_ssot), color="#eef2ff", alpha=0.68, zorder=1)

    for idx, (lbl, sig_lb, r_lo, r_hi, col, sig_txt) in enumerate(branches):
        axA1.barh(idx + 0.17, sig_lb, height=0.30, color=col, alpha=0.90,
                  edgecolor="#111111", lw=0.6, zorder=4)
        axA1.text(sig_lb + 0.015, idx + 0.17, rf"${sig_txt[:6]}$",
                  va="center", ha="left", fontsize=9.2, color=C_DARK, fontweight="bold", zorder=6)
        axA1.plot([r_lo, r_hi], [idx - 0.17, idx - 0.17], color=C_DARK, lw=2.4, zorder=5)
        axA1.scatter([r_lo, r_hi], [idx - 0.17, idx - 0.17], marker="|", s=46, color=C_DARK, lw=1.4, zorder=6)

    rmax_4_glob = f"{math.ceil(float(rmax_ssot) * 10000.0) / 10000.0:.4f}"
    axA1.plot([], [], color=C_DARK, lw=2.3, marker="|", markersize=6,
              label=rf"$R \in [{rmin_ssot[:6]}, {rmax_4_glob}]$")
    axA1.set_yticks(y_pos)
    axA1.set_yticklabels([b[0] for b in branches], fontsize=9.8)
    axA1.set_xlim(0.0, 1.09)
    axA1.set_ylim(-0.58, len(branches) - 0.35)
    axA1.set_xlabel(r"Support $\sigma$ (bars) & radius $R$ (brackets)")
    axA1.grid(axis="x", zorder=0)
    axA1.legend(loc="lower center", bbox_to_anchor=(0.48, 1.02), ncol=2,
                frameon=True, framealpha=0.95, fontsize=8.9, columnspacing=0.6, handletextpad=0.35)
    axA1.set_title(r"(a) Star-Shapedness & Dual-Tree Clearances", loc="left", y=1.28, fontsize=11.3)

    # --- Top-Right Panel (a, right): Dual spanning-tree 27-shift clearances ---
    axA2 = fig.add_subplot(gs[0, 1])

    clear_specs = [
        (r"$\delta_{\mathrm{noninc}}$",
         g2["min_ball_clearance_to_nonincident_faces_lb"], ssot["PubConstDeltaNonincLo"]["value_tex"], C_F3),
        (r"$\delta_{\mathrm{sing}}$",
         g2["min_ball_clearance_to_singular_strata_lb"], ssot["PubConstDeltaSingLo"]["value_tex"], C_F1),
        (r"$\delta_{\mathrm{intra}}$",
         g2["min_intra_family_ball_gap_lb"], ssot["PubConstDeltaIntraLo"]["value_tex"], C_F2),
        (r"$\delta_{\mathrm{cross}}$",
         g2["min_cross_family_ball_separation_lb"], ssot["PubConstDeltaCrossLo"]["value_tex"], C_PURPLE),
    ]
    yc = np.arange(len(clear_specs))
    axA2.axvline(0.20, color=C_RED, ls="--", lw=1.25, zorder=3,
                 label=r"Threshold $4\rho_{\mathrm{vol}} = 0.20$")

    for idx, (lbl, val_num, val_tex, col) in enumerate(clear_specs):
        axA2.barh(idx, val_num, height=0.50, color=col, alpha=0.90,
                  edgecolor="#111111", lw=0.6, zorder=4)
        axA2.text(val_num + 0.015, idx, rf"$\geq {val_tex[:6]}$",
                  va="center", ha="left", fontsize=9.4, color=C_DARK, fontweight="bold")

    frob1 = ssot["PubConstTreeOneInvFrobSqExact"]["value_tex"]
    frob2 = ssot["PubConstTreeTwoInvFrobSqExact"]["value_tex"]
    axA2.text(
        0.97, 0.08,
        r"$14$ balls, $27$ shifts" + "\n"
        r"Bareiss $|\det B_{\mathrm{red}}| = 1$" + "\n"
        rf"$\|B_{{\mathrm{{red}}}}^{{-1}}\|_F^2 \in \{{{frob1}, {frob2}\}}$",
        transform=axA2.transAxes, ha="right", va="bottom", fontsize=9.1,
        bbox=dict(boxstyle="round,pad=0.24", fc="#faf5ff", ec=C_PURPLE, lw=0.7),
        zorder=6,
    )
    axA2.set_yticks(yc)
    axA2.set_yticklabels([c[0] for c in clear_specs], fontsize=10.2)
    axA2.set_xlim(0.0, 0.88)
    axA2.set_ylim(-0.55, len(clear_specs) - 0.35)
    axA2.set_xlabel(r"$27$-shift $\mathbb{T}^3$ clearance ($\rho_{\mathrm{vol}} = 0.05$)")
    axA2.grid(axis="x", zorder=0)
    axA2.legend(loc="lower center", bbox_to_anchor=(0.50, 1.02), ncol=1,
                frameon=True, framealpha=0.95, fontsize=9.2)

    # --- Bottom Full-Width Panel (b): Variational Landscape & 2-Stage Upgrade ---
    axB = fig.add_subplot(gs[1, :])

    D_grid = np.linspace(0.0, 1.0, 500)
    cal_floor = -0.92 * (D_grid ** 0.80)
    lin_floor = -0.44 * D_grid
    quad_target = 0.82 * (D_grid ** 2)
    quad_cL1 = 1.05 * (D_grid ** 2)

    axB.fill_between(D_grid, -1.12, cal_floor, color="#fee2e2", alpha=0.45, zorder=1,
                     label=r"Excluded by calibration / linear floor")
    axB.fill_between(D_grid, cal_floor, lin_floor, color="#fef3c7", alpha=0.50, zorder=1,
                     label=r"Eliminated by shrinking-scale $P{\to}Y{\to}T$ ($m = m_*$)")
    axB.fill_between(D_grid, quad_target, 1.15, color="#dcfce7", alpha=0.42, zorder=1,
                     label=r"Certified quantitative $L^1(\mathbb{T}^3)$ stability cone")

    axB.axhline(0.0, color=C_GRAY, lw=0.85, ls=":", zorder=2)
    axB.plot(D_grid, cal_floor, color=C_F1, lw=2.0, ls="--", zorder=4,
             label=r"$W^{1,5}$ calibration: $\Delta P \geq -C_5 D^{4/5}$")
    axB.plot(D_grid, lin_floor, color=C_ORANGE, lw=2.0, ls="-.", zorder=5,
             label=r"Linear floor: $\Delta P \geq -m_* D$")
    axB.plot(D_grid, quad_cL1, color=C_F2, lw=1.4, ls=":", zorder=4,
             label=r"Stratified $C^{1,\alpha_*}$: $\Delta P \geq c_{L^1} D^2$")
    axB.plot(D_grid, quad_target, color="#15803d", lw=2.35, ls="-", zorder=6,
             label=r"Theorem 1.1(ii): $\Delta P \geq c_* D^2$")

    d_k = 0.45
    gamma_val = 0.42
    y_fk = gamma_val * (d_k ** 2)
    M_sel = 1.88
    D_left = (M_sel * d_k - y_fk) / (M_sel + 0.44)
    D_right = (y_fk + M_sel * d_k) / (M_sel - 0.44)
    assert 0.225 < D_left < d_k < D_right < 0.74
    D_cone = np.linspace(D_left, D_right, 400)
    v_cone = y_fk - M_sel * np.abs(D_cone - d_k)
    axB.plot(D_cone, v_cone, color=C_RED, lw=2.0, zorder=7,
             label=r"Selection cone $\gamma d_k^2 - (2m_*+1)|D - d_k|$")

    axB.scatter([0.0], [0.0], s=70, color=C_DARK, edgecolors="#ffffff", lw=0.85, zorder=9)
    axB.text(0.02, 0.06, r"$\mathcal{E}^* + a$", fontsize=10.0, fontweight="bold", color=C_DARK, ha="left", va="bottom")

    d_em = 0.14
    y_em = -0.58 * (d_em ** 0.80)
    axB.scatter([d_em], [y_em], s=55, marker="s", color=C_F1, edgecolors="#111111", lw=0.75, zorder=8)
    axB.annotate(
        r"1. Minimizer $\mathcal{E}^{(m)}$ of $P + m D$ ($r_m = c_{\mathrm{sc}}/m$):" + "\n"
        r"Shrinking-scale $P{\to}Y{\to}T + C^{1,\alpha_*}$ interp. $\Rightarrow \Delta P \geq -m_* D$",
        xy=(d_em, y_em), xytext=(0.03, -1.14),
        fontsize=9.4, color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.24", fc="#eff6ff", ec=C_F1, lw=0.75),
        arrowprops=dict(arrowstyle="->", color=C_F1, lw=1.1, connectionstyle="arc3,rad=-0.12"),
        zorder=10,
    )

    axB.scatter([d_k], [y_fk], s=58, marker="X", color=C_RED, edgecolors="#111111", lw=0.7, zorder=9)
    d_ek = 0.425
    y_ek = y_fk - M_sel * abs(d_ek - d_k) - 0.035
    axB.scatter([d_ek], [y_ek], s=62, marker="*", color=C_PURPLE, edgecolors="#111111", lw=0.7, zorder=9)

    axB.annotate(
        r"2. Selection $\mathcal{J}_k = P + (2m_*+1)|D - d_k|$:" + "\n"
        r"Traps $\frac{1}{2} d_k \leq D(\mathcal{E}_k) \leq 3 d_k$ at fixed $r_{\mathrm{macro}}$" + "\n"
        r"$\Rightarrow \mathcal{E}_k - a_k \in \mathcal{C}_{\delta_0,\alpha_*}(\Sigma^*) \Rightarrow c_{L^1} \leq \gamma < c_{L^1}$ (contradiction)",
        xy=(d_ek, y_ek), xytext=(0.02, 0.48),
        fontsize=9.4, color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.24", fc="#fff5f5", ec=C_RED, lw=0.75),
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.1, connectionstyle="arc3,rad=-0.16"),
        zorder=10,
    )

    axB.set_xlim(-0.03, 0.98)
    axB.set_ylim(-1.24, 1.08)
    axB.set_xlabel(r"Translation-invariant periodic $L^1(\mathbb{T}^3)$ distance $D(\mathcal{E}) = \inf_{a\in\mathbb{T}^3}\mathrm{d}(\mathcal{E}, \mathcal{E}^* + a)$ (schematic)")
    axB.set_ylabel(r"Perimeter deficit $\Delta P(\mathcal{E})$")
    axB.set_xticks([0.0, 0.225, d_k, 0.74, 0.92])
    axB.set_xticklabels([r"$0$", r"$\frac{1}{2}d_k$", r"$d_k$", r"$3d_k$", r"$\varepsilon_1$"], fontsize=10.2)
    axB.set_yticks([-0.8, -0.4, 0.0, 0.4, 0.8])
    axB.grid(True, zorder=0)
    axB.legend(
        loc="lower center", bbox_to_anchor=(0.50, 1.02), ncol=2,
        frameon=True, framealpha=0.95, fontsize=9.1, handlelength=1.6, columnspacing=1.0, handletextpad=0.4,
    )
    axB.set_title(r"(b) Two-Stage Upgrade: Linear Floor and $M$-Lipschitz Distance Penalty", y=1.41, fontsize=11.4)

    save_fig(fig, "fig4_l1_calibration_and_selection")


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("[OK] All 4 Paper 3 vector PDF figures + 300-DPI raster PNG previews generated.")


if __name__ == "__main__":
    main()
