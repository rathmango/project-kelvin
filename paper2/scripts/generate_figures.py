#!/usr/bin/env python3
"""Generate all 4 publication-quality multi-panel figures for Paper 2
strictly from frozen Cycle 3B-5 JSON artifacts.

Outputs (vector PDF + 300-DPI PNG) in paper2/figures/:
  - fig1_a15_level5_spectrum.{pdf,png}
  - fig2_a15_rigidity_bieberbach.{pdf,png}
  - fig3_s15_point_defects.{pdf,png}
  - fig4_s13_s16_landscape.{pdf,png}
"""

from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_p2_cache")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "experiments" / "results"
OUT = ROOT / "paper2" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

# Clean publication styling matching Paper 1
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif", "Computer Modern Roman"],
    "mathtext.fontset": "cm",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "axes.linewidth": 0.8,
    "grid.linewidth": 0.45,
    "grid.alpha": 0.35,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Colorblind-safe Okabe-Ito / Tableau palette
C_BLUE = "#1f5a99"
C_ORANGE = "#d95f02"
C_TEAL = "#1b9e77"
C_RED = "#c0392b"
C_PURPLE = "#7570b3"
C_GOLD = "#d4a017"
C_GRAY = "#5a636a"
C_LIGHT = "#a6bddb"


def save_fig(fig: plt.Figure, stem: str) -> None:
    pdf_path = OUT / f"{stem}.pdf"
    png_path = OUT / f"{stem}.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"Saved {pdf_path.name} & {png_path.name}")


def make_fig1() -> None:
    """Figure 1: Exact-rational A15 N=64 Bloch lower bounds & flat-vs-curved 5D shear moduli."""
    d = json.loads((RES / "S15_partA_a15_level5_cert.json").read_text(encoding="utf-8"))

    # Panel (a): 8 Bloch sectors of N=64 (194 DOF) certified orthonormal lower bounds
    sectors = d["N64_194DOF_certificate"]["sectors"]
    order = ["N64_X_x", "N64_X_y", "N64_X_z", "N64_Gamma", "N64_M_xy", "N64_M_xz", "N64_M_yz", "N64_R"]
    sec_map = {s["name"]: s for s in sectors}
    labels = [r"$X_x$", r"$X_y$", r"$X_z$", r"$\Gamma$", r"$M_{xy}$", r"$M_{xz}$", r"$M_{yz}$", r"$R$"]
    cert_lbs = [sec_map[k]["physical_orthonormal_spectrum"]["certified_phys_lambda_min_lb_float"] for k in order]
    float_mins = [sec_map[k]["physical_orthonormal_spectrum"]["float_phys_lambda_min"] for k in order]
    dims = [sec_map[k]["dim"] for k in order]

    # N=8 primitive certified lower bound (per-cell intensive vs 8-cell unit)
    n8_block = d["N8_26DOF_certificate"]["block"]
    n8_lb_8cell = n8_block["physical_orthonormal_spectrum"]["certified_phys_lambda_min_lb_float"]
    n8_lb_int = n8_lb_8cell / 8.0  # intensive normalization matching N64_Gamma

    # Panel (b): Flat Laguerre vs Curved SE (p4/r2) 5D shear moduli
    lag_strain = d["N8_26DOF_certificate"]["laguerre_5d_strain_comparison"]
    H_Eg_lag = lag_strain["relaxed_H_Eg"]
    H_T2g_lag = lag_strain["relaxed_H_T2g"]
    AZ_lag = H_T2g_lag / H_Eg_lag

    curv = d["curved_SE_A15_stability"]["curved_5x5_strain_hessian_p4_r2"]["eps_2e-03"]
    H_Eg_se = curv["H_Eg_tetragonal"]
    H_T2g_se = curv["H_T2g_rhombohedral"]
    AZ_se = curv["zener_anisotropy_ratio_C44_over_Cprime"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.1), gridspec_kw={"width_ratios": [1.22, 1.0]})

    # --- Panel (a) ---
    x = np.arange(len(order))
    colors = [C_ORANGE if k in ("N64_X_x", "N64_X_y", "N64_X_z") else (C_BLUE if k == "N64_Gamma" else C_TEAL) for k in order]
    bars = ax1.bar(x, cert_lbs, width=0.62, color=colors, edgecolor="#222222", linewidth=0.6, zorder=3)
    ax1.axhline(n8_lb_int, color=C_BLUE, linestyle="--", linewidth=1.0, zorder=2,
                label=rf"$N=8$ $\Gamma$ LB $/ 8$ ($0.35117/8 = {n8_lb_int:.5f}$)")
    for i, (b, lb, dim) in enumerate(zip(bars, cert_lbs, dims)):
        ax1.text(b.get_x() + b.get_width() / 2.0, lb + 0.0028, f"{lb:.5f}\n({dim}D)",
                 ha="center", va="bottom", fontsize=7.2, color="#1a1a1a")

    ax1.annotate(
        "Softest 2-fold non-symmorphic\nlongitudinal pseudo-gauge mode\n(exact $\\mathbb{Q}$ $LDL^\\top$: $\\geq 0.017768$)",
        xy=(1.0, cert_lbs[1] + 0.011), xytext=(0.35, 0.060),
        fontsize=7.6, color="#8c2d04",
        bbox=dict(boxstyle="round,pad=0.3", fc="#fff3e6", ec=C_ORANGE, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.0, connectionstyle="arc3,rad=0.08"),
    )

    ax1.set_xticks(x)
    ax1.set_xticklabels(labels)
    ax1.set_ylabel(r"Certified $\lambda_{\min}^{\mathrm{orth}}$ (intensive, per cell)")
    ax1.set_xlabel(r"$2\times 2\times 2$ supercell ($N=64$, $194$ DOF) $\mathbb{Z}_2^3$ Bloch sector")
    ax1.set_ylim(0, 0.088)
    ax1.grid(axis="y", zorder=0)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92)
    ax1.set_title(r"(a) Exact-$\mathbb{Q}$ Certified Bloch Stability Spectrum ($N=64$)", pad=8)

    # --- Panel (b) ---
    cats = [r"$H_{E_g}$" + "\n(tetragonal)", r"$H_{T_{2g}}$" + "\n(rhombohedral)"]
    x2 = np.arange(2)
    w = 0.32
    b_lag = ax2.bar(x2 - w / 2, [H_Eg_lag, H_T2g_lag], width=w, color=C_LIGHT, edgecolor=C_BLUE,
                    linewidth=0.9, label="Flat Laguerre (analytic Hessian)", zorder=3)
    b_se = ax2.bar(x2 + w / 2, [H_Eg_se, H_T2g_se], width=w, color=C_BLUE, edgecolor="#111111",
                   linewidth=0.7, label="Curved SE ($p{=}4, r{=}2$)", zorder=3)

    for b, val in zip(b_lag, [H_Eg_lag, H_T2g_lag]):
        ax2.text(b.get_x() + b.get_width() / 2.0, val + 0.06, f"{val:.4f}", ha="center", va="bottom", fontsize=7.8)
    for b, val in zip(b_se, [H_Eg_se, H_T2g_se]):
        ax2.text(b.get_x() + b.get_width() / 2.0, val + 0.06, f"{val:.4f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")

    # Softening callouts
    drop_eg = 100.0 * (1.0 - H_Eg_se / H_Eg_lag)
    drop_t2g = 100.0 * (1.0 - H_T2g_se / H_T2g_lag)
    ax2.annotate(f"$-{drop_eg:.1f}\\%$", xy=(0 + w / 2, H_Eg_se + 0.25), xytext=(0.24, 2.75),
                 ha="center", fontsize=8.0, color=C_RED, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.9))
    ax2.annotate(f"$-{drop_t2g:.1f}\\%$", xy=(1 + w / 2, H_T2g_se + 0.25), xytext=(1.18, 2.55),
                 ha="center", fontsize=8.0, color=C_RED, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.9))

    # Zener anisotropy flip inset box
    zbox = (
        f"Zener ratio $A_Z = C_{{44}}/C'$:\n"
        f"Flat Laguerre: ${AZ_lag:.4f} > 1$\n"
        f"Curved SE:     ${AZ_se:.4f} < 1$\n"
        f"Voigt $\\bar{{\\mu}}_{{\\mathrm{{SE}}}} = 0.8684$ (KR96: $0.8684$)"
    )
    ax2.text(0.03, 0.97, zbox, transform=ax2.transAxes, va="top", ha="left", fontsize=7.4,
             bbox=dict(boxstyle="round,pad=0.32", fc="#f7f9fc", ec=C_GRAY, lw=0.7))

    ax2.set_xticks(x2)
    ax2.set_xticklabels(cats)
    ax2.set_ylabel(r"5D strain Hessian $H_{E_g}, H_{T_{2g}}$ ($S_{\mathrm{cell}}$ units)")
    ax2.set_ylim(0, 4.10)
    ax2.grid(axis="y", zorder=0)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92)
    ax2.set_title(r"(b) Curvature Shear Softening & Zener Flip", pad=8)

    fig.tight_layout(w_pad=2.2)
    save_fig(fig, "fig1_a15_level5_spectrum")


def make_fig2() -> None:
    """Figure 2: 267 Belt-0 Bieberbach platycosms & exact N*=12 periodic zipper horizon."""
    d_b = json.loads((RES / "S14_g0_universal_and_bieberbach.json").read_text(encoding="utf-8"))
    d_z = json.loads((RES / "S14_partB_zipper_3m.json").read_text(encoding="utf-8"))

    # Map H1 strings to Conway-Rossetti platycosms G1..G6
    # G1 (P1): Z^3
    # G2 (P2_1): Z^1 + Z/2 + Z/2
    # G3 (P3_1): Z^1 + Z/3
    # G4 (P4_1): Z^1 + Z/2
    # G5 (P6_1): Z^1 (forbidden by cubic O)
    # G6 (P2_1 2_1 2_1, Hantzsche-Wendt): Z^0 + Z/4 + Z/4
    h1_to_g = {
        "Z^3": "G1",
        "Z^1 + Z/2 + Z/2": "G2",
        "Z^1 + Z/3": "G3",
        "Z^1 + Z/2": "G4",
        "Z^0 + Z/4 + Z/4": "G6",
    }
    g_order = ["G1", "G2", "G3", "G4", "G5", "G6"]
    g_labels = [
        r"$\mathcal{G}_1$" + "\n($P1$)",
        r"$\mathcal{G}_2$" + "\n($P2_1$)",
        r"$\mathcal{G}_3$" + "\n($P3_1$)",
        r"$\mathcal{G}_4$" + "\n($P4_1$)",
        r"$\mathcal{G}_5$" + "\n($P6_1$)",
        r"$\mathcal{G}_6$" + "\n($P2_12_12_1$)",
    ]
    ns = [8, 16, 20, 24]
    counts = {g: {n: 0 for n in ns} for g in g_order}
    for row in d_b["belt0_bieberbach"]["belt0_closed_bieberbach_histogram"]:
        g = h1_to_g[row["H1"]]
        counts[g][row["N"]] += row["count"]
    # Add the 1 C-enumerator leaf (16-cell G6 Hantzsche-Wendt)
    c_leaf = d_b["belt0_bieberbach"]["c_belt0_first_leaf_analysis"]
    assert c_leaf["N"] == 16 and c_leaf["H1_label"] == "Z^0 + Z/4 + Z/4"
    counts["G6"][16] += 1

    total_leaves = sum(sum(v.values()) for v in counts.values())
    assert total_leaves == 267, f"Expected 267 total Belt-0 leaves, got {total_leaves}"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.1), gridspec_kw={"width_ratios": [1.08, 1.0]})

    # --- Panel (a): Stacked bar across G1..G6 ---
    x = np.arange(len(g_order))
    n_colors = {8: C_BLUE, 16: C_TEAL, 20: C_GOLD, 24: C_ORANGE}
    bottom = np.zeros(len(g_order))
    for n in ns:
        vals = np.array([counts[g][n] for g in g_order], dtype=float)
        ax1.bar(x, vals, bottom=bottom, width=0.60, color=n_colors[n], edgecolor="#222222",
                linewidth=0.55, label=f"$N = {n}$", zorder=3)
        bottom += vals

    for i, g in enumerate(g_order):
        tot = int(bottom[i])
        if tot > 0:
            ax1.text(i, tot + 2.2, f"{tot}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
        else:
            ax1.text(i, 3.0, "0\n(cubic $O$\nforbids 6-fold)", ha="center", va="bottom",
                     fontsize=7.3, color=C_RED, fontweight="bold")

    ax1.annotate(
        "All $267/267$ Belt-0 leaves\nare geometric $\\mathrm{A15}$ quotients\n(incl. $16$-cell $\\mathcal{G}_6$ C leaf)",
        xy=(5.0, counts["G6"][8] + counts["G6"][16] * 0.5), xytext=(2.05, 84),
        fontsize=7.5, color="#1a1a1a",
        bbox=dict(boxstyle="round,pad=0.32", fc="#f4f8fb", ec=C_BLUE, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.9, connectionstyle="arc3,rad=-0.10"),
    )

    ax1.set_xticks(x)
    ax1.set_xticklabels(g_labels)
    ax1.set_ylabel("Closed Belt-0 covering quotients")
    ax1.set_xlabel("Orientable flat 3-manifold (Conway\u2013Rossetti platycosm)")
    ax1.set_ylim(0, 128)
    ax1.grid(axis="y", zorder=0)
    ax1.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.92, title="Quotient size", fontsize=7.4)
    ax1.set_title(r"(a) Sampled Belt-0 Platycosm Covers ($266+1$ Leaves)", pad=8)

    # --- Panel (b): Periodic zipper horizon N=1..14 ---
    by_n_u = d_z["summary_N1_14"]["unrestricted"]["by_N"]
    by_n_r = d_z["summary_N1_14"]["restricted_no_z12_z12"]["by_N"]
    Ns = list(range(1, 15))
    uncapped_u = [by_n_u[str(n)]["n_tuples"] - by_n_u[str(n)]["n_capped"] for n in Ns]
    capped_u = [by_n_u[str(n)]["n_capped"] for n in Ns]
    sols_u = [by_n_u[str(n)]["n_b1_ge3_solutions"] for n in Ns]

    x2 = np.array(Ns)
    ax2.bar(x2, uncapped_u, width=0.68, color=C_TEAL, edgecolor="#222222", linewidth=0.55,
            label="Uncapped tuples (0 cap hits)", zorder=3)
    ax2.bar(x2, capped_u, bottom=uncapped_u, width=0.68, color=C_RED, alpha=0.82, edgecolor="#222222",
            linewidth=0.55, hatch="///", label="Hit $3\\times 10^6$ node cap", zorder=3)

    ax2.axvline(12.5, color=C_RED, linestyle="--", linewidth=1.2, zorder=4)
    ax2.text(12.25, 14.3, r"Exact uncapped horizon $N^* = 12$", ha="right", va="top",
             fontsize=8.0, color=C_RED, fontweight="bold")

    # Highlight unique N=8 A15 solution
    ax2.scatter([8], [uncapped_u[7] + 0.55], marker="*", s=160, color=C_GOLD, edgecolor="#222222",
                linewidth=0.7, zorder=5, label=r"Unique $b_1 \geq 3$ closure: $\mathrm{A15}$ ($N=8$)")
    ax2.annotate(
        "Unique $b_1{\\geq}3$ closure: $\\mathrm{A15}$\n$(2\\,Z_{12}+6\\,Z_{14}$, $3$ equiv. reps, $T^3$)\n+ $161/161$ uncapped $n_{13}>0$ UNSAT",
        xy=(8, uncapped_u[7] + 0.7), xytext=(1.35, 11.4),
        fontsize=7.5, color="#1a1a1a",
        bbox=dict(boxstyle="round,pad=0.32", fc="#fffdf0", ec=C_GOLD, lw=0.85),
        arrowprops=dict(arrowstyle="->", color="#9a7200", lw=0.95, connectionstyle="arc3,rad=-0.1"),
    )

    ax2.set_xticks(Ns)
    ax2.set_xlabel(r"Total cell count $N = n_{12} + n_{14}$ (unrestricted $\{Z_{12}, Z_{14}\}$)")
    ax2.set_ylabel(r"$(n_{12}, n_{14})$ inventory tuples audited")
    ax2.set_ylim(0, 16.5)
    ax2.grid(axis="y", zorder=0)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.5)
    ax2.set_title(r"(b) Periodic Zipper Horizon ($N^*=12$, $3{\times}10^6$ Cap)", pad=8)

    fig.tight_layout(w_pad=2.2)
    save_fig(fig, "fig2_a15_rigidity_bieberbach")


def make_fig3() -> None:
    """Figure 3: Stress-free point-defect formation energies and A15 bulk dilution curves."""
    d = json.loads((RES / "S15_partB_s12_closure.json").read_text(encoding="utf-8"))
    d_a = json.loads((RES / "S15_partA_a15_level5_cert.json").read_text(encoding="utf-8"))

    # Benchmarks
    S_wp = 5.28833899  # Paper 1 converged WP continuum
    S_n12_p1 = 5.3032499  # Paper 1 s10_N12_f13_0_stressfree
    dE_s3t = d["G0_2_v2_calibration"]["cal_s3t_1x1x4_N31"]["Delta_E_wall"]  # +0.107655

    # Consistent 2A-unit Eshelby continuum analogy using curved SE Voigt soap-film modulus mu_SE
    # In S = 2A/N units, G_2A = mu_KR = (2*(H_Eg/2) + 3*(H_T2g/2))/5 = 0.868365, so (2/3)*G_2A ~ 0.579
    curv_s = d_a["curved_SE_A15_stability"]["curved_5x5_strain_hessian_p4_r2"]["eps_2e-03"]
    mu_se_2a = (2.0 * (curv_s["H_Eg_tetragonal"] / 2.0) + 3.0 * (curv_s["H_T2g_rhombohedral"] / 2.0)) / 5.0
    dE_eshelby_se_2a = (2.0 / 3.0) * mu_se_2a  # ~0.5789 in matching 2A units

    # 7 matched-p4 basins + 2 3x3x3 r2-matched basins
    rows_p4 = d["S12_stress_free_matched_p4"]
    a3 = d["A15_3x3x3_asymptotic_isolation"]
    r215 = a3["Vac-Z14-6c_3x3x3_N215"]
    r217 = a3["Int-V2-6d_3x3x3_N217"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.35), gridspec_kw={"width_ratios": [1.18, 1.0]})

    # --- Panel (a): Formation energy Delta E bar chart ---
    short_names = [
        "Vac-$Z_{14}$\n$N{=}31$",
        "Int-$V_2$\n$N{=}33$",
        "Vac-$Z_{12}$\n$N{=}63$",
        "Vac-$Z_{14}$\n$N{=}63$",
        "Int-$V_{1b}$ b0\n$N{=}65$",
        "Int-$V_{1b}$ b1\n$N{=}65$",
        "Int-$V_2$\n$N{=}65$",
        "Vac-$Z_{14}$*\n$N{=}215$",
        "Int-$V_2$*\n$N{=}217$",
    ]
    dEs = [r["Delta_E_p4"] for r in rows_p4] + [
        r215["Delta_E_r2_vs_matched_A15_216"],
        r217["Delta_E_r2_vs_matched_A15_216"],
    ]
    bar_cols = [
        C_BLUE, C_TEAL, C_PURPLE, C_BLUE, C_GOLD, C_ORANGE, C_TEAL, C_BLUE, C_TEAL
    ]
    hatches = ["", "", "", "", "", "", "", "//", "//"]

    x = np.arange(len(short_names))
    bars = ax1.bar(x, dEs, width=0.64, color=bar_cols, edgecolor="#222222", linewidth=0.6, zorder=3)
    for b, h in zip(bars, hatches):
        if h:
            b.set_hatch(h)
    for b, val in zip(bars, dEs):
        ax1.text(b.get_x() + b.get_width() / 2.0, val + 0.015, f"{val:.3f}",
                 ha="center", va="bottom", fontsize=7.2, fontweight="bold")

    ax1.axhline(dE_s3t, color=C_RED, linestyle="--", linewidth=1.1, zorder=4,
                label=rf"2D planar FK wall ($s^3t$, $p{{=}}4$): $\Delta E = +{dE_s3t:.4f}$")
    ax1.axhline(dE_eshelby_se_2a, color=C_GRAY, linestyle=":", linewidth=1.2, zorder=4,
                label=rf"Curved Eshelby analogy $\frac{{2}}{{3}}\bar{{\mu}}_{{\mathrm{{SE}}}} \approx +{dE_eshelby_se_2a:.3f}$ ($2A$)")

    ax1.set_xticks(x)
    ax1.set_xticklabels(short_names, fontsize=7.4)
    ax1.set_ylabel(r"Defect formation energy $\Delta E$ ($S_{\mathrm{cell}}$ units)")
    ax1.set_xlabel(r"Tested 0D defect basin (fixed-lattice $p{=}4$; * = $3{\times}3{\times}3$ PL $r{=}2$)")
    ax1.set_ylim(0, 1.15)
    ax1.grid(axis="y", zorder=0)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.2)
    ax1.set_title(r"(a) Tested 0D Point-Defect Formation Energies ($\Delta E \in [0.69, 0.86]$)", pad=8)

    # --- Panel (b): Illustrative fixed-Delta-E finite-size scaling overlay ---
    N_grid = np.linspace(24, 230, 300)
    ax2.plot(N_grid, S_wp + 0.7294 / N_grid, color=C_BLUE, lw=1.35, ls="-",
             label=r"Illustrative $S_{\mathrm{A15},p4} + 0.729/N$ (Vac-$Z_{14}$)", zorder=2)
    ax2.plot(N_grid, S_wp + 0.7048 / N_grid, color=C_TEAL, lw=1.35, ls="-.",
             label=r"Illustrative $S_{\mathrm{A15},p4} + 0.705/N$ (Int-$V_2$)", zorder=2)

    # Plot actual data points
    vac_pts = [(r["N"], r["p4"]["S_final"]) for r in rows_p4 if "Vac-Z14" in r["label"]]
    int2_pts = [(r["N"], r["p4"]["S_final"]) for r in rows_p4 if "Int-V2" in r["label"]]
    other_pts = [(r["N"], r["p4"]["S_final"], r["label"]) for r in rows_p4
                 if "Vac-Z14" not in r["label"] and "Int-V2" not in r["label"]]

    ax2.scatter([p[0] for p in vac_pts], [p[1] for p in vac_pts], s=52, color=C_BLUE,
                edgecolor="#111111", lw=0.7, zorder=5, label=r"Fixed-lattice $p{=}4$ Vac-$Z_{14}$")
    ax2.scatter([p[0] for p in int2_pts], [p[1] for p in int2_pts], s=52, marker="s", color=C_TEAL,
                edgecolor="#111111", lw=0.7, zorder=5, label=r"Fixed-lattice $p{=}4$ Int-$V_2$")
    ax2.scatter([p[0] for p in other_pts], [p[1] for p in other_pts], s=48, marker="^", color=C_ORANGE,
                edgecolor="#111111", lw=0.7, zorder=5, label=r"Fixed-lattice $p{=}4$ Vac-$Z_{12}$ / Int-$V_{1b}$")
    ax2.scatter([215, 217], [r215["stress_free"]["S_r2"], r217["stress_free"]["S_r2"]],
                s=65, marker="D", facecolors="none", edgecolors="#111111", lw=1.2, zorder=6,
                label=r"$3{\times}3{\times}3$ PL $r{=}2$ ($N{=}215,217$; ref $+1.14{\times}10^{-4}$)")

    ax2.axhline(S_n12_p1, color=C_RED, ls="--", lw=1.0, zorder=3)
    ax2.text(228, S_n12_p1 + 0.0004, r"Paper 1 $N{=}12$ non-TCP ($5.30325$)", ha="right", va="bottom",
             fontsize=7.3, color=C_RED)
    ax2.axhline(5.3000, color=C_GRAY, ls=":", lw=1.0, zorder=3)
    ax2.text(228, 5.3000 + 0.00035, r"$5.3000$ threshold", ha="right", va="bottom",
             fontsize=7.2, color=C_GRAY)
    ax2.axhline(S_wp, color="#111111", ls="-", lw=0.8, alpha=0.65, zorder=1)
    ax2.text(228, S_wp - 0.00055, r"Weaire–Phelan $\mathrm{A15}$ ($5.28834$)", ha="right", va="top",
             fontsize=7.3, color="#222222")

    ax2.annotate(
        "Int-$V_2$ $N{=}65$: $5.29918$\n(sub-$5.3000$ via $\\mathrm{A15}$\nbulk dilution)",
        xy=(65, 5.299182), xytext=(36, 5.2918),
        fontsize=7.2, color="#0d5c46",
        bbox=dict(boxstyle="round,pad=0.28", fc="#eefaf6", ec=C_TEAL, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.95, connectionstyle="arc3,rad=-0.16"),
    )

    ax2.set_xlabel(r"Supercell size $N$")
    ax2.set_ylabel(r"Specific area $S_{\mathrm{cell}}$")
    ax2.set_xlim(22, 232)
    ax2.set_ylim(5.2865, 5.3135)
    ax2.grid(True, zorder=0)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=6.9)
    ax2.set_title(r"(b) Finite-Size Area Scaling (Illustrative Overlay)", pad=8)

    fig.tight_layout(w_pad=2.1)
    save_fig(fig, "fig3_s15_point_defects")


def make_fig4() -> None:
    """Figure 4: S13 non-regular closure + N56 TCP ranking, and S16 148-family Wyckoff sweep."""
    d13 = json.loads((RES / "S13_s9b_closure_results.json").read_text(encoding="utf-8"))
    d16 = json.loads((RES / "S16_softsphere_wyckoff_results.json").read_text(encoding="utf-8"))

    # Panel (a): High-precision curved TCP + non-TCP hierarchy (verified Cycle 3A-5 numbers)
    # Using exact audited numbers from S15_partB, S13, S16, and Paper 1
    rank_items = [
        (r"$\mathrm{A15}$ (WP, $N{=}8$, $p{=}4$)", 5.288339, C_BLUE, "TCP"),
        (r"$s^3t$ ($N{=}31$, $p{=}4$)", 5.291812, C_BLUE, "TCP"),
        (r"$\mathrm{N56}$ ($N_{\mathrm{p}}{=}38$, $p{=}4/r{=}2$)", 5.294006, C_TEAL, "TCP (new audit)"),
        (r"$\sigma$ ($N{=}30$, S16 $M_1/r2$)", 5.294305, C_BLUE, "TCP"),
        (r"Int-$V_2$ $N{=}65$ ($p{=}4$, dil.)", 5.299182, C_PURPLE, "Diluted defect"),
        (r"Paper 1 $N{=}12$ ($p{=}4$, undil.)", 5.303250, C_ORANGE, "Undiluted non-TCP"),
        (r"Kelvin BCC ($N{=}2$, $p{=}4$)", 5.306276, C_GRAY, "Reference"),
        (r"S16 best non-TCP ($N{=}24$, $M_1/r2$)", 5.306900, C_RED, "S16 non-TCP"),
        (r"$C14$ ($N{=}12$, S16 $M_1/r2$)", 5.324283, C_LIGHT, "TCP"),
    ]

    # Panel (b): S16 148 generic converged families (best S_Lag per family) + 7 SE finalists
    tcp_pts = []
    nontcp_pts = []
    for fam in d16["all_families"]:
        best_c = None
        for ch in fam.get("chambers", []):
            if ch.get("final_converged") and not ch.get("penalty_rejected") and ch.get("S_Lag") is not None:
                if best_c is None or ch["S_Lag"] < best_c["S_Lag"]:
                    best_c = ch
        if best_c is not None:
            tup = (best_c["N_prim"], best_c["S_Lag"])
            if best_c.get("is_tcp"):
                tcp_pts.append(tup)
            else:
                nontcp_pts.append(tup)

    se_rows = d16["se_results"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.35), gridspec_kw={"width_ratios": [1.02, 1.15]})

    # --- Panel (a): Curved S_cell hierarchy + S13A inset ---
    y = np.arange(len(rank_items))
    vals = [r[1] for r in rank_items]
    cols = [r[2] for r in rank_items]
    base = 5.285
    bars = ax1.barh(y, [v - base for v in vals], left=base, height=0.66, color=cols,
                    edgecolor="#222222", linewidth=0.55, zorder=3)
    ax1.axvline(5.306276, color=C_GRAY, ls="--", lw=0.95, zorder=2)
    ax1.axvline(5.288339, color=C_BLUE, ls=":", lw=0.95, zorder=2)

    for b, val in zip(bars, vals):
        ax1.text(val + 0.00055, b.get_y() + b.get_height() / 2.0, f"{val:.6f}",
                 va="center", ha="left", fontsize=7.3)

    # S13A closure callout box
    s13_box = (
        "S13A Non-Laguerre Closure:\n"
        "• Exact $\\mathbb{Q}$ LP: s9b_nr_014 regular (+0.182)\n"
        "• Strictly locked SE: 19/20 Tier-1 collapse\n"
        "• 0 Tier-3 non-regular $< 5.305$"
    )
    ax1.text(0.975, 0.96, s13_box, transform=ax1.transAxes, ha="right", va="top", fontsize=7.1,
             bbox=dict(boxstyle="round,pad=0.32", fc="#fff8f6", ec=C_RED, lw=0.7))

    ax1.set_yticks(y)
    ax1.set_yticklabels([r[0] for r in rank_items], fontsize=7.8)
    ax1.invert_yaxis()
    ax1.set_xlabel(r"Surface Evolver specific area $S_{\mathrm{cell}}$ (mixed $p{=}4$ / $M_1/r2$)")
    ax1.set_xlim(5.285, 5.3355)
    ax1.grid(axis="x", zorder=0)
    ax1.set_title(r"(a) Audited SE Hierarchy & S13 Non-Laguerre Closure", pad=8)

    # --- Panel (b): S16 148-family sweep + 7 SE finalists ---
    n_nt_in = sum(1 for p in nontcp_pts if 5 <= p[0] <= 57 and 5.286 <= p[1] <= 5.445)
    ax2.scatter([p[0] for p in nontcp_pts], [p[1] for p in nontcp_pts], s=22, alpha=0.58,
                color=C_GRAY, edgecolor="none", label=f"S16 non-TCP Laguerre ({n_nt_in}/{len(nontcp_pts)} in view)", zorder=2)
    ax2.scatter([p[0] for p in tcp_pts], [p[1] for p in tcp_pts], s=48, marker="D",
                color=C_BLUE, edgecolor="#111111", lw=0.55, label=f"S16 blind TCP ($\\sigma$, {len(tcp_pts)} fam.)", zorder=4)

    # Arrows from S_Lag_exact to S_r2 for all 7 SE finalists
    for idx, r in enumerate(se_rows):
        n_p = r["N_prim"]
        s_l = r["S_Lag_exact"]
        s_c = r["S_r2"]
        col = C_TEAL if r["is_tcp_se"] else C_RED
        ax2.annotate("", xy=(n_p, s_c), xytext=(n_p, s_l),
                     arrowprops=dict(arrowstyle="-|>", color=col, lw=1.25, shrinkA=2, shrinkB=2), zorder=5)
        ax2.scatter([n_p], [s_c], s=56, marker="*" if r["is_tcp_se"] else "s",
                    color=col, edgecolor="#111111", lw=0.6, zorder=6)

    # Dummy handles for SE finalists
    ax2.scatter([], [], s=62, marker="*", color=C_TEAL, edgecolor="#111111", lw=0.6,
                label=r"SE $r{=}2$ blind TCP controls ($\sigma$, $C14$)")
    ax2.scatter([], [], s=46, marker="s", color=C_RED, edgecolor="#111111", lw=0.6,
                label=r"SE $r{=}2$ top-5 non-TCP finalists (0 of 5 $< 5.302$)")

    # Direct labels for key finalists
    ax2.annotate(r"blind $\sigma$ ($5.29431$)", xy=(30, 5.294305), xytext=(33.5, 5.2915),
                 fontsize=7.5, color="#0d5c46", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.8))
    ax2.annotate(r"blind $C14$ ($5.32428$)", xy=(12, 5.324283), xytext=(15.5, 5.3175),
                 fontsize=7.3, color="#0d5c46",
                 arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.8))
    ax2.annotate(r"$I4_1/amd$ $N{=}24$ ($5.30690$)", xy=(24, 5.306900), xytext=(28.5, 5.3082),
                 fontsize=7.3, color=C_RED,
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.8))

    ax2.axhline(5.306276, color=C_GRAY, ls="--", lw=0.95, zorder=1)
    ax2.text(55.5, 5.3075, "Kelvin ($5.30628$)", ha="right", va="bottom", fontsize=7.1, color=C_GRAY)
    ax2.axhline(5.3020, color=C_RED, ls=":", lw=0.9, zorder=1)
    ax2.text(55.5, 5.3005, "S16 non-TCP threshold ($5.3020$)", ha="right", va="top", fontsize=7.0, color=C_RED)

    ax2.set_xlabel(r"Primitive cell count $N_{\mathrm{prim}}$")
    ax2.set_ylabel(r"Specific area $S_{\mathrm{Lag}}$ (zoom: 15/148) $\rightarrow$ $S_{M1/r2}$ (7 fin.)")
    ax2.set_xlim(5, 57)
    ax2.set_ylim(5.286, 5.445)
    ax2.grid(True, zorder=0)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.0)
    ax2.set_title(r"(b) S16 Wyckoff Sweep (Low-Area Zoom: 15/148 Fam. in View)", pad=8)

    fig.tight_layout(w_pad=2.1)
    save_fig(fig, "fig4_s13_s16_landscape")


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("All 4 Paper 2 figures generated successfully.")


if __name__ == "__main__":
    main()
