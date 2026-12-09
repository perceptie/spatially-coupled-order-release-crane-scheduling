"""Build Fig. 6 : Matched Rail–Yard Interaction and Pickup-Release Semantics.

Exact IJPR interact.cls width: 143.40 mm x 82.00 mm (5.6455 in x 3.2283 in).
Reads ONLY unified Panel B matched 8-node staggered factorial and delivery-release records.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt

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
NODES = [f"N{i}" for i in range(1, 9)]


def build() -> None:
    apply_mpl_style()
    abc = json.loads(ABC_JSON.read_text())
    pb = {r["tag"]: r for r in abc["records"] if r["panel"] == "runs_panel_b" and r["complete"]}

    m11 = pb["B_s42_fixed_CSCO_M11"]["metrics"]["nodes_days"]
    m01 = pb["B_s42_poc_M01_RELAX_RAIL"]["metrics"]["nodes_days"]
    m10 = pb["B_s42_poc_M10_RELAX_YARD"]["metrics"]["nodes_days"]
    m00 = pb["B_s42_poc_M00_RELAX_BOTH"]["metrics"]["nodes_days"]
    deliv = pb["B_s42_poc_RELEASE_DELIVERY"]["metrics"]["nodes_days"]

    # Signed interaction I_b = (M11 - M01) - (M10 - M00) = M11 - M10 - M01 + M00
    inter = [m11[n] - m10[n] - m01[n] + m00[n] for n in NODES]
    # Signed delivery-release minus pickup-release shift (d)
    rel_diff = [deliv[n] - m11[n] for n in NODES]

    fig = plt.figure(figsize=(WIDTH_IN, 82.0 * MM_TO_IN))
    gs = gridspec.GridSpec(
        2, 1, figure=fig,
        height_ratios=[31, 31],
        left=0.145, right=0.975, top=0.935, bottom=0.105, hspace=0.34,
    )
    xs = list(range(len(NODES)))

    # Panel (a): Signed Rail x Yard interaction I_b (d)
    ax1 = fig.add_subplot(gs[0])
    style_axes(ax1, grid_axis="y")
    ax1.axhline(0.0, color=PALETTE["ink"], lw=LW["ref"], ls="-", zorder=2)
    ax1.vlines(xs, 0.0, inter, color=PALETTE["ink"], lw=1.05, zorder=3)
    ax1.scatter(xs, inter, s=30, marker="D", facecolor=PALETTE["csco_pp"], edgecolor=PALETTE["ink"], linewidths=0.6, zorder=4)

    # Annotate N8 and extreme points cleanly
    for idx in set([len(inter) - 1, inter.index(min(inter)), inter.index(max(inter))]):
        v = inter[idx]
        va = "bottom" if v >= 0 else "top"
        dy = 0.55 if v >= 0 else -0.55
        ax1.text(idx, v + dy, f"{v:+.2f} d", fontsize=7.2, color=PALETTE["pgb_pp"], ha="center", va=va, fontweight="bold" if idx == 7 else "normal")

    ypad1 = max(1.5, 0.25 * (max(inter) - min(inter)))
    ax1.set_ylim(min(min(inter) - ypad1, -1.5), max(max(inter) + ypad1, 2.0))
    ax1.set_xticks(xs)
    ax1.set_xticklabels([])
    ax1.set_ylabel(r"Interaction $\Delta_b$ (d)", fontsize=8.0)
    add_panel_label(ax1, "a", x=-0.16, y=1.06)

    # Panel (b): Delivery-release minus pickup-release completion shift (d)
    ax2 = fig.add_subplot(gs[1])
    style_axes(ax2, grid_axis="y")
    ax2.axhline(0.0, color=PALETTE["ink"], lw=LW["ref"], ls="-", zorder=2)
    ax2.vlines(xs, 0.0, rel_diff, color=PALETTE["ink"], lw=1.05, zorder=3)
    ax2.scatter(xs, rel_diff, s=30, marker="o", facecolor=PALETTE["shock"], edgecolor=PALETTE["ink"], linewidths=0.6, zorder=4)

    for idx in set([len(rel_diff) - 1, rel_diff.index(max(rel_diff)), rel_diff.index(min(rel_diff))]):
        v = rel_diff[idx]
        va = "bottom" if v >= 0 else "top"
        dy = 0.45 if v >= 0 else -0.45
        ax2.text(idx, v + dy, f"{v:+.2f} d", fontsize=7.2, color=PALETTE["shock"], ha="center", va=va, fontweight="bold" if idx == 7 else "normal")

    ypad2 = max(1.2, 0.25 * (max(rel_diff) - min(rel_diff)))
    ax2.set_ylim(min(min(rel_diff) - ypad2, -1.2), max(max(rel_diff) + ypad2, 1.5))
    ax2.set_xticks(xs)
    ax2.set_xticklabels(NODES, fontsize=7.8)
    ax2.set_xlabel("Basin configuration milestone (fixed-origin s42 matched trajectories)", fontsize=8.0, labelpad=2.0)
    ax2.set_ylabel(r"$C_{\mathrm{deliv}} - C_{\mathrm{pick}}$ (d)", fontsize=8.0)
    add_panel_label(ax2, "b", x=-0.16, y=1.06)

    pdf_p, png_p = save_clean(fig, OUT_DIR, "fig06_coupling_release", dpi=300)
    print(f"Saved Fig. 6: {pdf_p} and {png_p} (N8 inter={inter[-1]:+.2f} d, N8 rel={rel_diff[-1]:+.2f} d)")


if __name__ == "__main__":
    build()
