"""Build Fig. 5 : Unconfounded Search Depth Under Matched Admission & Lead-Time Sensitivity.

Exact IJPR interact.cls width: 143.40 mm x 100.00 mm (5.6455 in x 3.9370 in).
Reads ONLY unified Panel A (CSCO_PGB++ vs CSCO++, CSCO_PGB+ vs CSCO+) and Panel B lead-time sensitivity.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
DATA = REPO / "data"
OUT_DIR = REPO / "figures_rebuilt"
sys.path.insert(0, str(HERE))
from ijpr_style import (
    FONT, LW, MM_TO_IN, PALETTE, WIDTH_IN,
    add_panel_label, apply_mpl_style, save_clean, style_axes,
)

ABC_JSON = DATA / "panels_abc_sanitized.json"
DEV_SEEDS = [17, 42, 73, 101, 202]
ALL_SEEDS = [17, 42, 73, 101, 202, 303, 404, 505]


def build() -> None:
    apply_mpl_style()
    abc = json.loads(ABC_JSON.read_text())
    panel_a = {(r["policy"], r["seed"]): r for r in abc["records"] if r["panel"] == "runs_panel_a" and r["certified"]}
    panel_b = {r["tag"]: r for r in abc["records"] if r["panel"] == "runs_panel_b" and r["certified"]}

    fig = plt.figure(figsize=(WIDTH_IN, 115.0 * MM_TO_IN))
    outer = gridspec.GridSpec(
        2, 1, figure=fig,
        height_ratios=[40, 44],
        left=0.145, right=0.975, top=0.905, bottom=0.125, hspace=0.44,
    )

    # ==================================================================
    # Panel (a): Unconfounded Within-Mode Search Depth (LNS on minus LNS off)
    # ==================================================================
    ax1 = fig.add_subplot(outer[0])
    style_axes(ax1, grid_axis="x")
    ax1.axvline(0.0, color=PALETTE["ink"], lw=LW["ref"], ls="--", zorder=2)
    ax1.axhline(2.5, color=PALETTE["grid"], lw=0.85, ls=":", zorder=1)

    pairs = [
        ("CSCO+",  "CSCO_PGB+",  PALETTE["csco_plus"], "s", +0.16, r"Mode 1: CSCO+ $-$ PGB+"),
        ("CSCO++", "CSCO_PGB++", PALETTE["csco_pp"],   "D", -0.16, r"Mode 3: CSCO++ $-$ PGB++"),
    ]
    dxs = []
    for idx, s in enumerate(ALL_SEEDS):
        y = len(ALL_SEEDS) - 1 - idx
        is_dev = s in DEV_SEEDS
        for p_on, p_off, col, mk, dy, _ in pairs:
            if (p_on, s) in panel_a and (p_off, s) in panel_a:
                dx = panel_a[(p_on, s)]["metrics"]["nodes_days"]["N8"] - panel_a[(p_off, s)]["metrics"]["nodes_days"]["N8"]
                dxs.append(dx)
                ax1.hlines(y + dy, 0.0, dx, color=col, lw=0.85, alpha=0.65, zorder=2)
                ax1.scatter(
                    dx, y + dy, s=26, marker=mk,
                    facecolor=col if is_dev else "white",
                    edgecolor=col if not is_dev else PALETTE["ink"],
                    linewidths=0.95 if not is_dev else 0.55,
                    zorder=4,
                )

    ax1.set_yticks(list(range(len(ALL_SEEDS))))
    ax1.set_yticklabels([f"s{s}" for s in reversed(ALL_SEEDS)], fontsize=7.5)
    pad = max(1.5, 0.12 * (max(dxs + [1.0]) - min(dxs + [-1.0])))
    ax1.set_xlim(min(dxs + [-2.0]) - pad, max(dxs + [2.0]) + pad)
    ax1.set_ylim(-0.6, len(ALL_SEEDS) - 0.4)
    ax1.set_xlabel(r"Within-mode CCP–LNS effect $\Delta C$ (d; negative = deeper search faster)", fontsize=7.9, labelpad=2.0)
    add_panel_label(ax1, "a", x=-0.165, y=1.06)

    # Mark unpaired Mode 3 seeds transparently (s73: PGB++ exh., s303: CSCO++ exh.)
    ax1.text(-0.35, 5.0 - 0.16, "Mode 3: PGB++ B8 exh.", fontsize=6.4, color=PALETTE["pgb_pp"], ha="right", va="center", style="italic")
    ax1.text(-0.35, 2.0 - 0.16, "Mode 3: CSCO++ B8 exh.", fontsize=6.4, color=PALETTE["pgb_pp"], ha="right", va="center", style="italic")

    h1 = [
        Line2D([0], [0], marker="s", color="none", markerfacecolor=PALETTE["csco_plus"], markeredgecolor=PALETTE["ink"], markersize=4.6, label=r"Mode 1 (n=8): CSCO+ $-$ CSCO_PGB+"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=PALETTE["csco_pp"], markeredgecolor=PALETTE["ink"], markersize=4.6, label=r"Mode 3 (n=6): CSCO++ $-$ CSCO_PGB++"),
    ]
    ax1.legend(handles=h1, loc="upper right", bbox_to_anchor=(1.0, 1.25), ncol=2, fontsize=6.9, handletextpad=0.25, columnspacing=0.65)

    # ==================================================================
    # Panels (b1, b2): Fixed-Origin s42 Lead-Time Sensitivity L in {5,7,10,14,20} | ∞
    # ==================================================================
    finite_Ls = [5, 7, 10, 14, 20]
    tags_fin = [f"B_s42_fixed_L{L:02d}" for L in finite_Ls]
    tag_inf = "B_s42_fixed_Linf"

    c_n8_fin = [panel_b[t]["metrics"]["nodes_days"]["N8"] for t in tags_fin if t in panel_b]
    L_n8_fin = [L for L, t in zip(finite_Ls, tags_fin) if t in panel_b]
    dw_fin = [panel_b[t]["metrics"]["dwell"]["mean_excess_days"] for t in tags_fin if t in panel_b]

    c_n8_inf = panel_b[tag_inf]["metrics"]["nodes_days"]["N8"] if tag_inf in panel_b else None
    dw_inf = panel_b[tag_inf]["metrics"]["dwell"]["mean_excess_days"] if tag_inf in panel_b else None

    # Split lower half into two stacked subplots [b1 makespan, b2 dwell], each split into [82% numeric, 18% ∞ control]
    sub_b = outer[1].subgridspec(2, 1, height_ratios=[1, 1], hspace=0.22)
    gs_b1 = sub_b[0].subgridspec(1, 2, width_ratios=[82, 18], wspace=0.07)
    gs_b2 = sub_b[1].subgridspec(1, 2, width_ratios=[82, 18], wspace=0.07)

    ax_b1f = fig.add_subplot(gs_b1[0])
    ax_b1i = fig.add_subplot(gs_b1[1], sharey=ax_b1f)
    ax_b2f = fig.add_subplot(gs_b2[0])
    ax_b2i = fig.add_subplot(gs_b2[1], sharey=ax_b2f)

    # b1: Completion (N8, days)
    style_axes(ax_b1f, grid_axis="y")
    style_axes(ax_b1i, grid_axis="y")
    ax_b1i.spines["left"].set_visible(False)
    ax_b1i.tick_params(axis="y", left=False, labelleft=False)
    if L_n8_fin:
        ax_b1f.plot(L_n8_fin, c_n8_fin, color=PALETTE["csco_plus"], lw=LW["data"], marker="s", markersize=4.5, markeredgecolor=PALETTE["ink"], markeredgewidth=0.5, zorder=3)
    if c_n8_inf is not None:
        ax_b1i.scatter([0], [c_n8_inf], color=PALETTE["csco"], marker="o", s=26, edgecolor=PALETTE["ink"], linewidths=0.55, zorder=4)
        ax_b1i.text(0, c_n8_inf + 0.55, f"{c_n8_inf:.1f}", fontsize=7.0, ha="center", va="bottom", color=PALETTE["csco"])
    ax_b1f.set_xlim(3.5, 21.5)
    ax_b1f.set_ylim(417.3, 427.2)
    ax_b1f.set_xticks(finite_Ls)
    ax_b1f.set_xticklabels([])
    ax_b1i.set_xlim(-0.8, 0.8)
    ax_b1i.set_xticks([0])
    ax_b1i.set_xticklabels([])
    ax_b1f.set_ylabel("N8 makespan (d)", fontsize=7.8)
    ax_b1f.set_title("Fixed-origin s42 lead-time sweep (Mode 1, full 8-node horizon)", fontsize=7.7, loc="left", pad=4.0, color=PALETTE["secondary"])
    add_panel_label(ax_b1f, "b", x=-0.20, y=1.14)

    # b2: Mean excess dwell (days)
    style_axes(ax_b2f, grid_axis="y")
    style_axes(ax_b2i, grid_axis="y")
    ax_b2i.spines["left"].set_visible(False)
    ax_b2i.tick_params(axis="y", left=False, labelleft=False)
    if L_n8_fin:
        ax_b2f.plot(L_n8_fin, dw_fin, color=PALETTE["csco_pp"], lw=LW["data"], marker="D", markersize=4.3, markeredgecolor=PALETTE["ink"], markeredgewidth=0.5, zorder=3)
    if dw_inf is not None:
        ax_b2i.scatter([0], [dw_inf], color=PALETTE["csco"], marker="o", s=26, edgecolor=PALETTE["ink"], linewidths=0.55, zorder=4)
        ax_b2i.text(0, dw_inf + 0.35, f"{dw_inf:.1f}", fontsize=7.0, ha="center", va="bottom", color=PALETTE["csco"])
    ax_b2f.set_xlim(3.5, 21.5)
    ax_b2f.set_ylim(4.9, 9.8)
    ax_b2f.set_xticks(finite_Ls)
    ax_b2f.set_xticklabels([str(x) for x in finite_Ls], fontsize=7.6)
    ax_b2f.set_xlabel(r"Admission lead-time buffer $L_{\mathrm{d}}$ (d)", fontsize=8.0, labelpad=2.0)
    ax_b2i.set_xlim(-0.8, 0.8)
    ax_b2i.set_xticks([0])
    ax_b2i.set_xticklabels([r"$\infty$"], fontsize=8.5)
    ax_b2i.set_xlabel("Mode 1\n(gate open)", fontsize=6.9, labelpad=1.5)
    ax_b2f.set_ylabel("Mean excess dwell (d)", fontsize=7.8)

    pdf_p, png_p = save_clean(fig, OUT_DIR, "fig05_depth_leadtime", dpi=300)
    print(f"Saved Fig. 5: {pdf_p} and {png_p}")


if __name__ == "__main__":
    build()
