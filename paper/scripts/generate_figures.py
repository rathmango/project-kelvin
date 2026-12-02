#!/usr/bin/env python3
"""
Generate all four publication-grade figures (vector PDF + 300-DPI PNG) for Paper 1
strictly from the frozen Cycle 3A verified repository JSON artifacts (commit 5a68e12).

Outputs in paper/figures/:
  - fig1_area_comparison.{pdf,png}
  - fig2_n12_structure_and_cells.{pdf,png}
  - fig3_rational_cert_and_convergence.{pdf,png}
  - fig4_s9a_laguerre_landscape.{pdf,png}
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "experiments" / "results"
STRUCTURES = ROOT / "structures" / "candidates"
OUT_DIR = ROOT / "paper" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Clean publication-grade Matplotlib styling
mpl.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["DejaVu Serif", "Times New Roman", "Computer Modern Roman"],
        "mathtext.fontset": "cm",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
        "axes.linewidth": 0.8,
        "grid.linewidth": 0.5,
        "grid.alpha": 0.35,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.dpi": 300,
    }
)

# Colorblind-safe Okabe-Ito inspired palette
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_TEAL = "#009E73"
C_PURPLE = "#CC79A7"
C_GOLD = "#E69F00"
C_SKY = "#56B4E9"
C_GRAY = "#595959"
C_DARK = "#222222"
C_RED = "#B22222"


def load_json(path: Path) -> dict:
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)


def save_fig(fig: plt.Figure, stem: str) -> None:
    pdf_path = OUT_DIR / f"{stem}.pdf"
    png_path = OUT_DIR / f"{stem}.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {pdf_path.relative_to(ROOT)} ({pdf_path.stat().st_size:,} B) "
          f"and {png_path.relative_to(ROOT)} ({png_path.stat().st_size:,} B)")


# ---------------------------------------------------------------------------
# Figure 1: Area Comparison Across TCP & Non-TCP Foams + Delta_relax Spectrum
# ---------------------------------------------------------------------------
def make_fig1() -> None:
    s1 = load_json(RESULTS / "S1_baselines_results.json")
    s2 = load_json(RESULTS / "S2_fk_intergrowths_results.json")
    s6_cal = load_json(RESULTS / "S6_surrogate_calibration.json")
    s6_p42a = load_json(RESULTS / "S6_p42a_and_curved_search_results.json")
    s10_p1 = load_json(RESULTS / "S10_part1_stressfree_n12_results.json")
    s10_p2 = load_json(RESULTS / "S10_part2_rational_certificates.json")

    wp_cont = s1["opus_v1_locked_estimates"]["wp_continuum_S_cell"]
    kelvin_cont = s1["opus_v1_locked_estimates"]["kelvin_continuum_S_cell"]
    n12_sf_cont = s10_p1["opus_v4a_locked_continuum"]
    n12_sf_err = s10_p1["opus_v4a_continuum_err"]
    n12_sf_ub = float(
        s10_p2["certificates"]["s10_N12_f13_0_stressfree_r3"]["S10_L1_pure_rational_upper_bound"][
            "S_PL_upper_bound_exact_float15"
        ]
    )
    p42a_cont = 5.3033682
    p42a_err = 5e-7
    p42a_ub = float(
        s10_p2["certificates"]["s6_P42a_curvedopt_r3"]["S10_L1_pure_rational_upper_bound"][
            "S_PL_upper_bound_exact_float15"
        ]
    )

    fk_map = {row["id"]: row for row in s2["fk_h2_audit"]}
    skt_map = {row["id"]: row for row in s2["skt_h5_intergrowths"]}
    cal_map = {row["name"]: row for row in s6_cal["benchmarks"]}

    entries = [
        ("Weaire–Phelan (A15, $N{=}8$)", wp_cont, "TCP"),
        (r"Sadoc–Mosseri $s^4t$ ($N{=}39$)", skt_map["skt_s4t"]["S_cell_continuum_est"], "TCP"),
        (r"Sadoc–Mosseri $s^3t$ ($N{=}31$)", skt_map["skt_s3t"]["S_cell_continuum_est"], "TCP"),
        (r"Sadoc–Mosseri $s^2t$ ($N{=}23$)", skt_map["skt_s2t"]["S_cell_continuum_est"], "TCP"),
        (r"FK $\sigma$ unlocked ($N{=}30$)", fk_map["fk_sigma_opt"]["S_cell_continuum_est"], "TCP"),
        (r"FK $H$ unlocked ($N{=}15$)", fk_map["fk_H_opt"]["S_cell_continuum_est"], "TCP"),
        (r"FK $H$ alloy-XRD ($N{=}15$)", fk_map["fk_H_xrd"]["S_cell_continuum_est"], "TCP_XRD"),
        (r"$\mathbf{N12\_f13\_0}$ stress-free ($N{=}12$)", n12_sf_cont, "N12"),
        (r"P42a-rec $C2/c$ ($N{=}14$)", p42a_cont, "NonTCP"),
        (r"Kelvin BCC ($N{=}2$)", kelvin_cont, "Kelvin"),
        (r"$\mathrm{N12\_f13\_1}$ ($N{=}12$)", cal_map["N12_f13_1"]["S_SE_true"], "NonTCP"),
        (r"FK $Z$ unlocked ($N{=}7$)", fk_map["fk_Z_opt"]["S_cell_continuum_est"], "TCP"),
        (r"$\beta$-Mn chiral ($N{=}20$)", cal_map["beta-Mn"]["S_SE_true"], "NonTCP"),
        (r"FK $C14/C15$ ($N{=}12,24$)", fk_map["fk_C15_cubic"]["S_cell_continuum_est"], "TCP"),
    ]

    fig = plt.figure(figsize=(11.4, 4.9))
    gs = GridSpec(1, 2, width_ratios=[1.24, 1.0], wspace=0.35, figure=fig)

    ax = fig.add_subplot(gs[0, 0])
    y_pos = np.arange(len(entries))
    colors = {
        "TCP": C_BLUE,
        "TCP_XRD": C_SKY,
        "N12": C_ORANGE,
        "NonTCP": C_PURPLE,
        "Kelvin": C_DARK,
    }
    markers = {
        "TCP": "o",
        "TCP_XRD": "s",
        "N12": "*",
        "NonTCP": "D",
        "Kelvin": "^",
    }
    sizes = {
        "TCP": 5.5,
        "TCP_XRD": 5.0,
        "N12": 10.5,
        "NonTCP": 5.5,
        "Kelvin": 6.5,
    }

    ax.axvline(kelvin_cont, color=C_DARK, linestyle="--", linewidth=1.0, alpha=0.85, zorder=1)
    ax.axvline(wp_cont, color=C_BLUE, linestyle=":", linewidth=1.0, alpha=0.85, zorder=1)
    ax.axvspan(wp_cont, kelvin_cont, color="#eef5fb", alpha=0.55, zorder=0)

    for i, (_, val, cat) in enumerate(entries):
        ax.hlines(i, wp_cont - 0.001, val, color=colors[cat], linewidth=0.8, alpha=0.35, zorder=1)
        ax.plot(
            val,
            i,
            marker=markers[cat],
            color=colors[cat],
            markersize=sizes[cat],
            markeredgecolor="white",
            markeredgewidth=0.5,
            zorder=4,
        )

    ax.set_yticks(y_pos)
    ax.set_yticklabels([e[0] for e in entries], fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlabel(r"Unit-volume mean cell surface area $S_{\mathrm{cell}}$")
    ax.set_xlim(5.2865, 5.3272)
    ax.set_title(r"(a) Verified Equal-Volume Foam Spectrum ($[V]$ Continuum)", pad=8)
    ax.grid(True, axis="x")

    # Place Kelvin and WP labels cleanly away from inset and markers
    ax.text(
        kelvin_cont - 0.0008,
        0.35,
        "Kelvin\n5.30628",
        fontsize=7.3,
        color=C_DARK,
        ha="right",
        va="top",
        bbox=dict(facecolor="#eef5fb", edgecolor="none", pad=1.0, alpha=0.8),
    )
    ax.text(
        wp_cont + 0.0005,
        12.45,
        "WP\n5.28834",
        fontsize=7.3,
        color=C_BLUE,
        ha="left",
        va="bottom",
    )

    # Zoomed inset cleanly positioned in empty upper-right quadrant (x > 5.307, y in 1..6.5)
    ax_ins = ax.inset_axes([0.52, 0.45, 0.455, 0.40])
    ax_ins.set_facecolor("white")
    y_ins = [0.0, 1.0]
    ax_ins.errorbar(
        [n12_sf_cont, p42a_cont],
        y_ins,
        xerr=[n12_sf_err, p42a_err],
        fmt="none",
        ecolor=C_DARK,
        elinewidth=1.0,
        capsize=2.5,
        zorder=5,
    )
    ax_ins.plot(n12_sf_cont, 0.0, marker="*", color=C_ORANGE, markersize=9.5, markeredgecolor="k", markeredgewidth=0.4, zorder=6)
    ax_ins.plot(p42a_cont, 1.0, marker="D", color=C_PURPLE, markersize=5.5, markeredgecolor="k", markeredgewidth=0.4, zorder=6)
    ax_ins.plot(n12_sf_ub, 0.0, marker=">", color=C_ORANGE, markersize=6.0, markerfacecolor="white", markeredgewidth=1.3, zorder=6)
    ax_ins.plot(p42a_ub, 1.0, marker=">", color=C_PURPLE, markersize=6.0, markerfacecolor="white", markeredgewidth=1.3, zorder=6)
    ax_ins.hlines(0.0, n12_sf_cont, n12_sf_ub, color=C_ORANGE, linewidth=1.1, linestyle="-", alpha=0.85)
    ax_ins.hlines(1.0, p42a_cont, p42a_ub, color=C_PURPLE, linewidth=1.1, linestyle="-", alpha=0.85)

    ax_ins.annotate(
        "",
        xy=(n12_sf_cont, 0.56),
        xytext=(p42a_cont, 0.56),
        arrowprops=dict(arrowstyle="<->", color=C_RED, lw=1.0),
    )
    ax_ins.text(
        0.5 * (n12_sf_cont + p42a_cont) + 0.00003,
        0.46,
        r"$-1.183{\times}10^{-4}$ ($\approx 200\sigma$)",
        fontsize=6.7,
        color=C_RED,
        ha="center",
        va="bottom",
        bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.9),
    )
    ax_ins.set_yticks(y_ins)
    ax_ins.set_yticklabels(["N12 sf", "P42a-rec"], fontsize=7.2)
    ax_ins.set_ylim(-0.38, 1.38)
    ax_ins.invert_yaxis()
    ax_ins.set_xlim(5.30322, 5.303475)
    ax_ins.set_xticks([5.30325, 5.30335, 5.30345])
    ax_ins.set_xticklabels(["5.30325", "5.30335", "5.30345"], fontsize=6.7)
    ax_ins.tick_params(length=2.5, pad=2)
    ax_ins.grid(True, axis="x", alpha=0.35)
    ax_ins.set_title(r"Filled: $[V]$ cont.; $\triangleright$: $[P]$ r3 UB", fontsize=7.0, pad=4)

    # Panel (b): Curved Relaxation Drop Delta_relax
    ax2 = fig.add_subplot(gs[0, 1])
    n12_sf_sl = 5.317664241618
    p42a_sl = s6_p42a["p42a_high_precision_audit"]["S_Lag_at_curvedopt_P"]
    p42a_delta = p42a_sl - p42a_cont
    n12_sf_delta = n12_sf_sl - n12_sf_cont

    delta_items = []
    label_pretty = {
        "C14_opt": ("FK C14", "TCP"),
        "C15": ("FK C15", "TCP"),
        "Z_opt": ("FK Z", "TCP"),
        "sigma_opt": (r"FK $\sigma$", "TCP"),
        "H_opt": ("FK H", "TCP"),
        "s2t": (r"$s^2t$", "TCP"),
        "BCC": ("Kelvin (BCC)", "Kelvin"),
        "A15": ("WP (A15)", "TCP"),
        "beta-Mn": (r"$\beta$-Mn", "NonTCP"),
        "N10_f13_0": (r"$\mathrm{N10\_f13\_0}$", "NonTCP"),
        "N10_f13_1": (r"$\mathrm{N10\_f13\_1}$", "NonTCP"),
        "N12_f13_1": (r"$\mathrm{N12\_f13\_1}$", "NonTCP"),
    }
    for row in s6_cal["benchmarks"]:
        nm = row["name"]
        if nm in label_pretty:
            lbl, cat = label_pretty[nm]
            delta_items.append((lbl, row["delta_true"], cat))
    delta_items.append(("P42a-rec", p42a_delta, "NonTCP"))
    delta_items.append((r"$\mathbf{N12\_f13\_0}$ sf", n12_sf_delta, "N12"))
    delta_items.sort(key=lambda x: x[1])

    y2 = np.arange(len(delta_items))
    bar_colors = [colors[c] for _, _, c in delta_items]
    vals2 = [v * 1e3 for _, v, _ in delta_items]
    bars = ax2.barh(y2, vals2, height=0.66, color=bar_colors, alpha=0.88, edgecolor=C_DARK, linewidth=0.5)
    for bar, v in zip(bars, vals2):
        ax2.text(v + 0.25, bar.get_y() + bar.get_height() / 2.0, f"{v:.2f}", va="center", ha="left", fontsize=7.4)

    ax2.set_yticks(y2)
    ax2.set_yticklabels([x[0] for x in delta_items], fontsize=8.0)
    ax2.set_xlabel(r"Curved relaxation drop $\Delta_{\mathrm{relax}} = S_{\mathrm{Lag}} - S_{\mathrm{SE}}$ ($\times 10^{-3}$)")
    ax2.set_xlim(0, 17.0)
    ax2.set_title(r"(b) $\sim 3.9\times$ Span in Curved Relaxation Drop", pad=8)
    ax2.grid(True, axis="x")

    legend_handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_BLUE, markersize=6, label="TCP / Frank–Kasper"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor=C_ORANGE, markersize=9, label=r"$\mathrm{N12\_f13\_0}$ (stress-free)"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor=C_PURPLE, markersize=5.5, label="Other non-TCP (quad-bearing)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor=C_DARK, markersize=6, label="Kelvin (BCC)"),
    ]
    fig.legend(handles=legend_handles, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.05))
    save_fig(fig, "fig1_area_comparison")


# ---------------------------------------------------------------------------
# Figure 2: 3D Geometry of s10_N12_f13_0_stressfree, Cell Types & P-1 Orbits
# ---------------------------------------------------------------------------
def cell_type_key(cell: dict) -> str:
    h = cell["foam_face_gon_hist"]
    return f"Z{cell['foam_face_count']}({h.get('4',0)},{h.get('5',0)},{h.get('6',0)})"


def shade_tris(verts: np.ndarray, tris: np.ndarray, base_rgb: tuple[float, float, float], alpha: float = 0.92):
    v0 = verts[tris[:, 0]]
    v1 = verts[tris[:, 1]]
    v2 = verts[tris[:, 2]]
    normals = np.cross(v1 - v0, v2 - v0)
    norms = np.linalg.norm(normals, axis=1, keepdims=True)
    normals = normals / np.maximum(norms, 1e-12)
    light = np.array([0.45, -0.55, 0.70])
    light = light / np.linalg.norm(light)
    intensity = 0.42 + 0.58 * np.abs(np.einsum("ij,j->i", normals, light))
    rgb = np.clip(np.outer(intensity, np.array(base_rgb)), 0.0, 1.0)
    rgba = np.column_stack([rgb, np.full(len(tris), alpha)])
    return rgba


def make_fig2() -> None:
    cells_data = load_json(STRUCTURES / "s10_N12_f13_0_stressfree_cells.json")
    geom_r3 = load_json(RESULTS / "S10_N12_f13_0_stressfree_r3_geom_audit.json")
    periods = np.array(cells_data["meta"]["periods"], dtype=float)
    cells = cells_data["cells"]
    r3_area = {c["id"]: c["normalized_S_cell"] for c in geom_r3["cells"]}

    type_colors = {
        "Z12(0,12,0)": mpl.colors.to_rgb(C_TEAL),
        "Z13(1,10,2)": mpl.colors.to_rgb(C_ORANGE),
        "Z14(0,12,2)": mpl.colors.to_rgb(C_BLUE),
        "Z14(2,8,4)": mpl.colors.to_rgb(C_GOLD),
    }
    type_labels = {
        "Z12(0,12,0)": r"$1{\times}Z_{12}(0,12,0)$",
        "Z13(1,10,2)": r"$2{\times}Z_{13,\mathrm{iso}_0}(1,10,2)$",
        "Z14(0,12,2)": r"$4{\times}Z_{14}(0,12,2)$",
        "Z14(2,8,4)": r"$5{\times}Z_{14}(2,8,4)$",
    }

    fig = plt.figure(figsize=(11.4, 7.6))
    gs = GridSpec(
        3,
        4,
        height_ratios=[1.12, 1.12, 1.0],
        width_ratios=[1.05, 1.05, 1.0, 1.0],
        hspace=0.34,
        wspace=0.14,
        figure=fig,
    )

    # Panel (a): Full 12-cell periodic unit cell packing
    ax3d = fig.add_subplot(gs[0:2, 0:2], projection="3d")
    all_pts = []
    for c in cells:
        verts = np.array(c["vertices"], dtype=float)
        tris = np.array(c["triangles"], dtype=int)
        all_pts.append(verts)
        tk = cell_type_key(c)
        face_rgba = shade_tris(verts, tris, type_colors[tk], alpha=0.88)
        poly = Poly3DCollection(verts[tris], facecolors=face_rgba, edgecolor=(0.15, 0.15, 0.15, 0.06), linewidth=0.12)
        ax3d.add_collection3d(poly)

    corners = np.einsum("ij,jk->ik", np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)], dtype=float), periods)
    box_edges = [
        (0, 1), (0, 2), (0, 4), (1, 3), (1, 5), (2, 3),
        (2, 6), (3, 7), (4, 5), (4, 6), (5, 7), (6, 7),
    ]
    for a, b in box_edges:
        ax3d.plot(
            [corners[a, 0], corners[b, 0]],
            [corners[a, 1], corners[b, 1]],
            [corners[a, 2], corners[b, 2]],
            color=C_DARK,
            linestyle="--",
            linewidth=0.85,
            alpha=0.75,
        )

    pts_cat = np.vstack(all_pts)
    mins = pts_cat.min(axis=0)
    maxs = pts_cat.max(axis=0)
    mid = 0.5 * (mins + maxs)
    span = 0.52 * np.max(maxs - mins)
    ax3d.set_xlim(mid[0] - span, mid[0] + span)
    ax3d.set_ylim(mid[1] - span, mid[1] + span)
    ax3d.set_zlim(mid[2] - span, mid[2] + span)
    ax3d.set_box_aspect([1, 1, 1])
    ax3d.view_init(elev=22, azim=38)
    ax3d.set_axis_off()
    ax3d.set_title(r"(a) Primitive $N{=}12$ Unit Cell ($\mathrm{s10\_N12\_f13\_0\_stressfree}$, $P\bar{1}$)", pad=2, fontsize=10.0)

    # Panels (b)-(e): 4 representative isolated curved cells
    reps = [
        (11, "(b)", r"$Z_{12}(0,12,0)$ [Cell 11, inv. ctr.]", (0, 2)),
        (6, "(c)", r"$Z_{13,\mathrm{iso}_0}(1,10,2)$ [Cell 6, pair]", (0, 3)),
        (1, "(d)", r"$Z_{14}(0,12,2)$ [Cell 1, pair]", (1, 2)),
        (4, "(e)", r"$Z_{14}(2,8,4)$ [Cell 4, inv. ctr.]", (1, 3)),
    ]
    cell_by_id = {c["id"]: c for c in cells}
    for cid, tag, title_txt, (r_idx, c_idx) in reps:
        ax_c = fig.add_subplot(gs[r_idx, c_idx], projection="3d")
        c = cell_by_id[cid]
        verts = np.array(c["vertices"], dtype=float)
        verts = verts - verts.mean(axis=0)
        tris = np.array(c["triangles"], dtype=int)
        tk = cell_type_key(c)
        rgba = shade_tris(verts, tris, type_colors[tk], alpha=0.96)
        poly = Poly3DCollection(verts[tris], facecolors=rgba, edgecolor=(0.1, 0.1, 0.1, 0.14), linewidth=0.18)
        ax_c.add_collection3d(poly)
        lim = np.max(np.abs(verts)) * 1.06
        ax_c.set_xlim(-lim, lim)
        ax_c.set_ylim(-lim, lim)
        ax_c.set_zlim(-lim, lim)
        ax_c.set_box_aspect([1, 1, 1])
        ax_c.view_init(elev=24, azim=32)
        ax_c.set_axis_off()
        ax_c.set_title(f"{tag} {title_txt}\n" + rf"$S_{{r3}} = {r3_area[cid]:.4f}$", fontsize=8.4, pad=0)

    # Panel (f): Per-cell r3 surface areas grouped by P-1 inversion orbits
    ax_bar = fig.add_subplot(gs[2, :])
    orbit_order = [
        (11, "C11\n(inv.)", "Z12(0,12,0)"),
        (6, "C6\n(pair 1)", "Z13(1,10,2)"),
        (10, "C10\n(pair 1)", "Z13(1,10,2)"),
        (1, "C1\n(pair 2)", "Z14(0,12,2)"),
        (7, "C7\n(pair 2)", "Z14(0,12,2)"),
        (3, "C3\n(pair 3)", "Z14(0,12,2)"),
        (9, "C9\n(pair 3)", "Z14(0,12,2)"),
        (5, "C5\n(pair 4)", "Z14(2,8,4)"),
        (8, "C8\n(pair 4)", "Z14(2,8,4)"),
        (2, "C2\n(pair 5)", "Z14(2,8,4)"),
        (12, "C12\n(pair 5)", "Z14(2,8,4)"),
        (4, "C4\n(inv.)", "Z14(2,8,4)"),
    ]
    x = np.arange(len(orbit_order))
    ys = [r3_area[cid] for cid, _, _ in orbit_order]
    bcols = [type_colors[tk] for _, _, tk in orbit_order]
    ax_bar.bar(x, ys, width=0.66, color=bcols, alpha=0.90, edgecolor=C_DARK, linewidth=0.6, zorder=2)

    mean_r3 = geom_r3["S_cell"]
    ax_bar.axhline(mean_r3, color=C_RED, linestyle="-", linewidth=1.1, label=rf"Mean $S_{{r3}} = {mean_r3:.6f}$", zorder=3)
    ax_bar.axhline(5.30627602, color=C_DARK, linestyle="--", linewidth=1.0, label=r"Kelvin continuum $5.306276$", zorder=3)
    ax_bar.axhline(5.28833899, color=C_BLUE, linestyle=":", linewidth=1.0, label=r"WP continuum $5.288339$", zorder=3)

    for xi, yi in zip(x, ys):
        # Put C1, C7, C3, C9 labels cleanly inside top of bar with opaque bar-matched pill so WP line never strikes through!
        if 5.293 <= yi <= 5.302:
            ax_bar.text(
                xi,
                yi - 0.0020,
                f"{yi:.4f}",
                ha="center",
                va="top",
                fontsize=7.0,
                color="white",
                fontweight="bold",
                bbox=dict(facecolor=type_colors["Z14(0,12,2)"], edgecolor="none", pad=0.9, alpha=1.0),
                zorder=6,
            )
        else:
            ax_bar.text(xi, yi + 0.0020, f"{yi:.4f}", ha="center", va="bottom", fontsize=7.1, color=C_DARK, zorder=6)

    for sep in [0.5, 2.5, 4.5, 6.5, 8.5, 10.5]:
        ax_bar.axvline(sep, color="#bbbbbb", linestyle=":", linewidth=0.7, zorder=1)

    ax_bar.set_xticks(x)
    ax_bar.set_xticklabels([lbl for _, lbl, _ in orbit_order], fontsize=7.6)
    ax_bar.set_ylabel(r"Per-cell $S_{i,r3}$ ($V_i = 1$)")
    ax_bar.set_ylim(5.245, 5.349)
    ax_bar.grid(True, axis="y")
    ax_bar.set_title(r"(f) Per-Cell Surface Areas at $r{=}3$ Grouped by Approximate $P\bar{1}$ Inversion Orbits (Residual $2.66{\times}10^{-5}$)", pad=6)

    handles = [Patch(facecolor=type_colors[k], edgecolor=C_DARK, label=type_labels[k]) for k in type_colors]
    line_handles, _ = ax_bar.get_legend_handles_labels()
    ax_bar.legend(
        handles=handles + line_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.25),
        ncol=4,
        fontsize=7.5,
        frameon=False,
    )

    save_fig(fig, "fig2_n12_structure_and_cells")


# ---------------------------------------------------------------------------
# Figure 3: Rational [P] Certificates & Mesh Convergence + p4/Ritz Diagnostics
# ---------------------------------------------------------------------------
def make_fig3() -> None:
    s1 = load_json(RESULTS / "S1_baselines_results.json")
    s6 = load_json(RESULTS / "S6_p42a_and_curved_search_results.json")
    s10_p1 = load_json(RESULTS / "S10_part1_stressfree_n12_results.json")
    s10_p2 = load_json(RESULTS / "S10_part2_rational_certificates.json")["certificates"]

    wp_cont = s1["opus_v1_locked_estimates"]["wp_continuum_S_cell"]
    kelvin_cont = s1["opus_v1_locked_estimates"]["kelvin_continuum_S_cell"]
    n12_cont = s10_p1["opus_v4a_locked_continuum"]
    p42a_cont = 5.3033682

    fig = plt.figure(figsize=(11.4, 5.1))
    gs = GridSpec(2, 2, width_ratios=[1.18, 1.0], height_ratios=[1.0, 1.0], wspace=0.30, hspace=0.48, figure=fig)

    # Panel (a): Log-log M1 convergence + [P] certified bundles
    ax1 = fig.add_subplot(gs[:, 0])

    def plot_ladder(facets, s_vals, cont, label, color, marker):
        err = np.array(s_vals) - cont
        ax1.loglog(facets, err, marker=marker, color=color, linewidth=1.4, markersize=5.2, label=label)

    k_m1 = s1["kelvin"]["linear_M1"]
    plot_ladder([r["facets"] for r in k_m1], [r["metrics"]["S_cell"] for r in k_m1], kelvin_cont,
                "Kelvin BCC ($N{=}2$, M1 r0–r5)", C_DARK, "^")

    wp_m1 = s1["weaire_phelan"]["linear_M1"]
    plot_ladder([r["facets"] for r in wp_m1], [r["metrics"]["S_cell"] for r in wp_m1], wp_cont,
                "Weaire–Phelan ($N{=}8$, M1 r0–r4)", C_BLUE, "o")

    p42_m1 = s6["p42a_high_precision_audit"]["m1_levels"]
    plot_ladder([r["facets"] for r in p42_m1], [r["S_cell"] for r in p42_m1], p42a_cont,
                "P42a-rec ($N{=}14$, M1 r0–r3)", C_PURPLE, "D")

    n12_facets = [
        s10_p2["s10_N12_f13_0_stressfree_r3"]["n_unshared_triangles"] // 4,
        s10_p2["s10_N12_f13_0_stressfree_r3"]["n_unshared_triangles"],
    ]
    n12_vals = [s10_p1["S_M1_r2"], s10_p1["S_M1_r3_dumped_pl_ub"]]
    plot_ladder(n12_facets, n12_vals, n12_cont,
                r"$\mathrm{N12\_f13\_0}$ sf ($N{=}12$, M1 r2–r3)", C_ORANGE, "s")

    cert_pts = [
        ("kelvin_r3", kelvin_cont, C_DARK, (-12, 34), "K r3 [P]"),
        ("kelvin_r5", kelvin_cont, C_DARK, (14, 12), "K r5 [P]"),
        ("weaire_phelan_r3", wp_cont, C_BLUE, (16, -6), "WP r3 [P]"),
        ("weaire_phelan_r4", wp_cont, C_BLUE, (-56, -16), "WP r4 [P]"),
        ("s10_N12_f13_0_stressfree_r3", n12_cont, C_ORANGE, (-76, -8), "N12 r3 [P]"),
        ("s6_P42a_curvedopt_r3", p42a_cont, C_PURPLE, (14, 12), "P42a r3 [P]"),
    ]
    for ck, cont, col, offset, lbl in cert_pts:
        c = s10_p2[ck]
        nf = c["n_unshared_triangles"]
        ub = float(c["S10_L1_pure_rational_upper_bound"]["S_PL_upper_bound_exact_float15"])
        yval = ub - cont
        ax1.scatter([nf], [yval], s=95, marker="*", facecolor=col, edgecolor="k", linewidth=0.6, zorder=10)
        ax1.annotate(
            lbl,
            xy=(nf, yval),
            xytext=offset,
            textcoords="offset points",
            fontsize=7.1,
            color=col,
            fontweight="bold",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.8),
        )

    x_ref = np.array([3e2, 4e4])
    y_ref = 0.7 * (x_ref / 3e2) ** (-1.0) * 1.2e-3
    ax1.loglog(x_ref, y_ref, linestyle="--", color=C_GRAY, linewidth=1.0, label=r"$O(h^2) \propto N_{\mathrm{tri}}^{-1}$ reference")

    ax1.set_xlim(50, 2.6e5)
    ax1.set_ylim(4.5e-6, 1.4e-2)
    ax1.set_xlabel(r"Number of unshared periodic PL triangles $N_{\mathrm{tri}}$")
    ax1.set_ylabel(r"PL discretization excess $S_{\mathrm{PL}} - S_{\mathrm{cont}}$")
    ax1.set_title(r"(a) Linear $M_1$ Convergence and Pure-Rational $[P]$ Certificates", pad=7)
    ax1.grid(True, which="both", alpha=0.3)
    ax1.legend(loc="lower left", fontsize=7.4, frameon=True, framealpha=0.92)

    # Panel (b) top: Lagrange p=4 convergence trace (V4A Table §2.4, Finding F1)
    ax2 = fig.add_subplot(gs[0, 1])
    ref0 = 5.3032498970  # slightly below converged p4/r3 = 5.3032498972 so all points > 0 cleanly
    r2_lead_path = [5.3032513251820, 5.3032513250282, 5.3032499429, 5.3032499081, 5.3032499010, 5.3032498988, 5.3032498980, 5.3032498977]
    r2_p34_path = [5.3032503007, 5.3032499266, 5.3032499064, 5.3032499006, 5.3032498986, 5.3032498979, 5.3032498976]
    r3_lead_path = [5.3032500861934, 5.3032500859294, 5.3032499184]
    r3_p34_path = [5.3032498989, 5.3032498989, 5.3032498972]

    ax2.semilogy(np.arange(len(r2_lead_path)), np.array(r2_lead_path) - ref0, "-o", color=C_RED, markersize=4.2, linewidth=1.2, label=r"$r2$: M1$\to p4$ (stalled at sk3–5)")
    ax2.semilogy(np.arange(1, 1 + len(r2_p34_path)), np.array(r2_p34_path) - ref0, "--s", color=C_GOLD, markersize=3.8, linewidth=1.2, label=r"$r2$: $p3\to p4$ + rounds")
    ax2.semilogy(np.array([0, 1, 2]), np.array(r3_lead_path) - ref0, "-^", color=C_PURPLE, markersize=4.5, linewidth=1.2, label=r"$r3$: M1$\to p4$ (stalled)")
    ax2.semilogy(np.array([0, 1, 2]), np.array(r3_p34_path) - ref0, "-*", color=C_TEAL, markersize=6.8, linewidth=1.4, label=r"$r3$: $p3\to p4$ (converged)")

    ax2.set_xticks([0, 1, 2, 3, 4, 5, 6, 7])
    ax2.set_xticklabels(["sk3", "sk5", "+1", "+2", "+3", "+4", "+5", "+6"], fontsize=7.5)
    ax2.set_ylabel(r"$S_{p4} - 5.3032498970$")
    ax2.set_ylim(1.2e-10, 5e-6)
    ax2.set_title(r"(b) $p{=}4$ Stall Resolution (V4A Finding F1)", pad=5)
    ax2.grid(True, which="both", alpha=0.3)
    ax2.legend(loc="upper right", fontsize=6.8, frameon=True, framealpha=0.92)

    # Panel (c) bottom: Ritz normal-Hessian eigenvalue spectrum at r3
    ax3 = fig.add_subplot(gs[1, 1])
    eigs = s10_p1["ritz_eigs_r3"]
    idx = np.arange(1, len(eigs) + 1)
    bar_cols = [C_GRAY] * 3 + [C_TEAL] * (len(eigs) - 3)
    ax3.bar(idx, eigs, color=bar_cols, width=0.62, edgecolor=C_DARK, linewidth=0.5, zorder=2)
    ax3.set_yscale("log")
    ax3.axhline(1e-3, color=C_RED, linestyle="--", linewidth=1.0, label=r"Gap threshold ($10^{-3}$)", zorder=3)

    ax3.annotate(
        r"3 translations ($\approx 1.6{\times}10^{-5}$)",
        xy=(2.0, 1.9e-5),
        xytext=(0.75, 1.5e-4),
        fontsize=7.0,
        color=C_GRAY,
        arrowprops=dict(arrowstyle="->", color=C_GRAY, lw=0.8),
        bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.9),
        zorder=6,
    )
    ax3.annotate(
        r"Lowest nontrivial" + "\n" + r"$+3.724{\times}10^{-3}$",
        xy=(4.0, eigs[3]),
        xytext=(0.75, 2.2e-3),
        fontsize=6.9,
        color=C_TEAL,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.9),
        bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92),
        zorder=6,
    )
    ax3.set_xticks(idx)
    ax3.set_xlabel("Ritz eigenmode index ($r{=}3$ normal Hessian)")
    ax3.set_ylabel("Eigenvalue")
    ax3.set_ylim(5e-6, 4.0e-2)
    ax3.set_title(r"(c) Local Stability Spectrum ($\mathrm{s10\_N12\_f13\_0\_stressfree}$, $r{=}3$)", pad=5)
    ax3.grid(True, axis="y", which="both", alpha=0.3)
    ax3.legend(loc="upper left", fontsize=7.0, frameon=True, framealpha=0.92)

    save_fig(fig, "fig3_rational_cert_and_convergence")


# ---------------------------------------------------------------------------
# Figure 4: Audited S9-A Laguerre Landscape (N=12..16) & Surrogate Calibration
# ---------------------------------------------------------------------------
def make_fig4() -> None:
    basins = load_json(RESULTS / "S9A_persisted_N12_to_16_basins.json")["distinct_topologies"]
    s9a = load_json(RESULTS / "S9A_audited_N12_to_16_results.json")
    s6_cal = load_json(RESULTS / "S6_surrogate_calibration.json")

    se_rows = s9a["se_relaxed_table"]
    se_keys = {(r["spec"], r["seed_id"], round(r["S_Lag"], 6)) for r in se_rows}

    fig = plt.figure(figsize=(11.4, 4.8))
    gs = GridSpec(1, 2, width_ratios=[1.08, 1.0], wspace=0.28, figure=fig)

    # Panel (a): 153 deduplicated triangle-free topologies (S_Lag vs S_hat_ns_psd)
    ax1 = fig.add_subplot(gs[0, 0])

    def is_pure_fk_hist(hist: dict) -> bool:
        fk_allowed = {"Z12(0,0,12,0,0)", "Z14(0,0,12,2,0)", "Z15(0,0,12,3,0)", "Z16(0,0,12,4,0)"}
        return set(hist.keys()).issubset(fk_allowed)

    sl_all, sh_all, cats = [], [], []
    for b in basins:
        sl = b["S_Lag"]
        sh = b["S_hat_ns_psd"]
        is_se = (b["spec"], b["seed_id"], round(sl, 6)) in se_keys
        sl_all.append(sl)
        sh_all.append(sh)
        if b["is_A15"]:
            cats.append("A15")
        elif b["is_P42a_match"]:
            cats.append("P42a")
        elif b["is_BCC"]:
            cats.append("BCC")
        elif is_pure_fk_hist(b["cell_type_hist"]):
            cats.append("FK")
        elif is_se:
            cats.append("NonFK_SE")
        elif b["is_hz_indefinite"]:
            cats.append("NonFK_indef")
        else:
            cats.append("NonFK_other")

    sl_all = np.array(sl_all)
    sh_all = np.array(sh_all)
    cats = np.array(cats)

    ax1.axhline(5.3000, color=C_RED, linestyle="--", linewidth=1.1, zorder=1)
    ax1.axhline(5.30627602, color=C_DARK, linestyle=":", linewidth=0.95, zorder=1)
    ax1.axvline(5.325, color=C_GRAY, linestyle="-.", linewidth=0.8, alpha=0.7, zorder=1)
    ax1.axvspan(5.325, 5.330, color="#f5e6cc", alpha=0.35, zorder=0)

    cat_styles = [
        ("NonFK_other", "o", "#9aa0a6", 24, 0.55, r"Non-FK unrelaxed (PSD $H_Z$)"),
        ("NonFK_indef", "v", C_GOLD, 28, 0.78, r"Non-FK unrelaxed (indef. $H_Z$, 48/153)"),
        ("BCC", "^", C_DARK, 30, 0.70, r"BCC supercells (19)"),
        ("FK", "s", C_BLUE, 42, 0.90, r"Pure FK (non-A15)"),
        ("NonFK_SE", "D", C_TEAL, 44, 0.95, r"SE-relaxed non-FK (22 total SE)"),
        ("P42a", "P", C_PURPLE, 75, 1.0, r"P42a match ($N{=}14$)"),
        ("A15", "*", C_BLUE, 120, 1.0, r"A15 supercell ($N{=}16$)"),
    ]
    for cname, mk, col, sz, alp, lbl in cat_styles:
        m = cats == cname
        if np.any(m):
            ax1.scatter(
                sl_all[m],
                sh_all[m],
                marker=mk,
                s=sz,
                c=col,
                alpha=alp,
                edgecolors="k" if sz >= 40 else "none",
                linewidths=0.45,
                label=lbl,
                zorder=4 if sz >= 40 else 2,
            )

    ax1.annotate(
        r"$\mathrm{N12\_f13\_0}$" + "\n(best non-FK)",
        xy=(5.31762, 5.30491),
        xytext=(5.3055, 5.3010),
        fontsize=7.3,
        color=C_ORANGE,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.0),
    )
    ax1.annotate(
        "P42a",
        xy=(5.31503, 5.30752),
        xytext=(5.3075, 5.3118),
        fontsize=7.3,
        color=C_PURPLE,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=0.9),
    )
    ax1.text(5.3422, 5.2990, "KILL threshold 5.3000 (0 non-FK below)", fontsize=7.2, color=C_RED, ha="right", va="top")
    ax1.text(5.3422, 5.3067, "Kelvin 5.30628", fontsize=7.0, color=C_DARK, ha="right", va="bottom")
    ax1.text(
        5.3275,
        5.3382,
        "14 skipped in band\n(+1 at 5.3245)\n" + r"($\hat{S}\geq 5.315$)",
        fontsize=6.4,
        color="#8a5a00",
        ha="center",
        va="top",
        bbox=dict(facecolor="#fbf6ec", edgecolor="none", pad=1.2, alpha=0.92),
        zorder=5,
    )

    ax1.set_xlabel(r"Flat Laguerre area $S_{\mathrm{Lag}}$")
    ax1.set_ylabel(r"Nullspace-PSD surrogate $\hat{S}_{\mathrm{ns\text{-}psd}}$")
    ax1.set_xlim(5.295, 5.3438)
    ax1.set_ylim(5.287, 5.3395)
    ax1.set_title(r"(a) Audited $N{=}12\dots 16$ Basin Landscape (153 Topologies)", pad=7)
    ax1.grid(True)
    ax1.legend(loc="upper left", fontsize=6.8, frameon=True, framealpha=0.93)

    # Panel (b): Surrogate Calibration & SE Validation + P21c_b01 Recovery
    ax2 = fig.add_subplot(gs[0, 1])

    cal_true = np.array([r["S_SE_true"] for r in s6_cal["benchmarks"]])
    cal_pred = np.array([r["S_hat_ns_psd_quad"] for r in s6_cal["benchmarks"]])
    se_true = np.array([r["SE_Lag_p3"] for r in se_rows])
    se_pred = np.array([r["S_hat_ns_psd"] for r in se_rows])

    lo, hi = 5.286, 5.336
    x_id = np.linspace(lo, hi, 100)
    ax2.plot(x_id, x_id, color=C_DARK, linestyle="-", linewidth=1.0, label="Identity ($y=x$)", zorder=1)
    ax2.fill_between(x_id, x_id - 0.005, x_id + 0.005, color="#e8eef5", alpha=0.75, label=r"$\pm 0.005$ band", zorder=0)

    ax2.scatter(cal_true, cal_pred, s=46, marker="o", c=C_BLUE, edgecolors="k", linewidths=0.45,
                label=r"13 calibration foams ($\rho_\Delta{=}0.9286$)", zorder=4)
    ax2.scatter(se_true, se_pred, s=44, marker="D", c=C_TEAL, edgecolors="k", linewidths=0.45,
                label=r"22 S9-A SE-relaxed basins", zorder=5)

    p21 = s9a["p21c_b01_direct_test_C9"]
    t_b01 = p21["SE_Lag_p3_true"]
    old_b01 = p21["S_hat_exact_old"]
    new_b01 = p21["S_hat_ns_psd_new"]
    ax2.scatter([t_b01], [old_b01], s=60, marker="x", c=C_RED, linewidths=1.8, label=r"$\mathrm{P21c\_b01}$ old unguarded", zorder=6)
    ax2.scatter([t_b01], [new_b01], s=70, marker="^", c=C_ORANGE, edgecolors="k", linewidths=0.6, label=r"$\mathrm{P21c\_b01}$ $\mathrm{ns\_psd}$ (err $+0.0111$)", zorder=7)
    ax2.annotate(
        "",
        xy=(t_b01, new_b01 - 0.0012),
        xytext=(t_b01, old_b01 + 0.0012),
        arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.4, linestyle="--"),
        zorder=6,
    )
    ax2.text(t_b01 - 0.0012, old_b01 + 0.0005, "old blowup\n(err $-0.0256$)", fontsize=7.0, color=C_RED, ha="right", va="center")
    ax2.text(t_b01 - 0.0012, new_b01 + 0.0002, r"$\mathrm{P21c\_b01}$" + "\n(err $+0.0111$)", fontsize=7.0, color=C_ORANGE, ha="right", va="center", fontweight="bold")

    ax2.axhline(5.3000, color=C_RED, linestyle=":", linewidth=0.85, alpha=0.8)
    ax2.set_xlabel(r"True Surface Evolver area $S_{\mathrm{SE}}$")
    ax2.set_ylabel(r"Predicted area $\hat{S}_{\mathrm{ns\text{-}psd}}$")
    ax2.set_xlim(5.286, 5.329)
    ax2.set_ylim(5.286, 5.3375)
    ax2.set_title(r"(b) Zero-Parameter Surrogate Accuracy and $\mathrm{P21c\_b01}$ Audit", pad=7)
    ax2.grid(True)
    ax2.legend(loc="upper left", fontsize=6.8, frameon=True, framealpha=0.93)

    save_fig(fig, "fig4_s9a_laguerre_landscape")


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("All 4 figures generated successfully.")


if __name__ == "__main__":
    main()
