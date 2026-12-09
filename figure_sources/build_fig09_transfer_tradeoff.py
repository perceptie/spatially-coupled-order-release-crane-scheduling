"""Build Fig. 9 : Generated-Configuration Transfer and Congestion Trade-Offs.

Exact IJPR interact.cls width: 143.40 mm x 92.00 mm (5.6455 in x 3.6220 in).
Reads ONLY freshly audited unified Panel D evidence (evidence/ijpr_20261206/panel_d_transfer/panel_d_summary.json).
"""
from __future__ import annotations

import json
import statistics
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
    FONT, K_MARKER, LW, MM_TO_IN, PALETTE, WIDTH_IN,
    add_panel_label, apply_mpl_style, save_clean, style_axes,
)

DATA_JSON = DATA / "panel_d_transfer_summary.json"

# Canonical 14 configurations ordered by fleet size K then density/yards
TOPO_ORDER = [
    ("K3_Y2_tan15_med",      3, "C1"),
    ("K4_Y2_tan05_med",      4, "C2"),
    ("K4_Y2_tan15_loose",    4, "C3"),
    ("K4_Y2_tan15_med",      4, "C4"),
    ("K4_Y2_tan15_tight",    4, "C5"),
    ("K4_Y2_tan25_med",      4, "C6"),
    ("K4_Y3_tan15_med",      4, "C7"),
    ("K5_Y2_tan15_med",      5, "C8"),
    ("K5_Y3_tan15_med",      5, "C9"),
    ("K5_Y3_tan25_med",      5, "C10"),
    ("K6_Y2_tan15_med",      6, "C11"),
    ("K6_Y3_tan15_multigate",6, "C12"),
    ("K6_Y3_tan15_zoned",    6, "C13"),
    ("K6_Y3_tan25_tight",    6, "C14"),
]

ARMS_ORDERED = [
    ("LEGACY_FULL",           "Legacy full",    PALETTE["baseline_dark"]),
    ("CSCO",                  "CSCO",           PALETTE["csco"]),
    ("CSCO-Cascade",          "CSCO-Casc",      PALETTE["csco"]),
    ("CSCO+-Cascade",         "CSCO+-Casc",     PALETTE["csco_plus"]),
    ("CSCO+-Cascade-Adapt50", "CSCO+-Adapt50",  PALETTE["csco_pp"]),
]
SEEDS = [42, 101, 202]


def build() -> None:
    apply_mpl_style()
    raw = json.loads(DATA_JSON.read_text())
    mt = [r for r in raw["topo_records"] if r["group"] == "multi_topo_14x3"]
    by_key = {(r["topology"], r["seed"], r["arm"]): r for r in mt}

    fig = plt.figure(figsize=(WIDTH_IN, 102.0 * MM_TO_IN))
    gs = gridspec.GridSpec(
        2, 1, figure=fig,
        height_ratios=[41, 41],
        left=0.225, right=0.985, top=0.875, bottom=0.095, hspace=0.56,
    )

    # ==================================================================
    # Panel (a): 5 Policies x 14 Configurations x 3 Seed Slots Dot-Matrix
    # ==================================================================
    ax1 = fig.add_subplot(gs[0])
    style_axes(ax1, grid_axis="")
    ax1.spines["left"].set_visible(False)
    ax1.spines["bottom"].set_color(PALETTE["grid"])

    # Light alternating column shading by fleet size K=3, 4, 5, 6
    k_spans = [(0, 0, "K = 3"), (1, 6, "K = 4"), (7, 9, "K = 5"), (10, 13, "K = 6")]
    for idx_k, (c0, c1, klabel) in enumerate(k_spans):
        if idx_k % 2 == 1:
            ax1.axvspan(c0 - 0.48, c1 + 0.48, color=PALETTE["bg_light"], zorder=0)
        # Bracket line & K label cleanly above top row
        xm = 0.5 * (c0 + c1)
        ax1.plot([c0 - 0.35, c1 + 0.35], [4.75, 4.75], color=PALETTE["secondary"], lw=0.65, clip_on=False)
        ax1.text(xm, 4.92, klabel, fontsize=7.6, fontweight="bold", color=PALETTE["ink"], ha="center", va="bottom", clip_on=False)

    # Subtle row separator lines
    for r_idx in range(len(ARMS_ORDERED)):
        ax1.axhline(r_idx, color=PALETTE["grid"], lw=0.35, zorder=1)

    seed_offsets = [-0.22, 0.0, 0.22]
    for r_idx, (arm_key, arm_label, col) in enumerate(ARMS_ORDERED):
        y = len(ARMS_ORDERED) - 1 - r_idx  # top = Legacy full, bottom = CSCO+-Adapt50
        cert_cnt = 0
        for c_idx, (topo, _, _) in enumerate(TOPO_ORDER):
            for s, dx in zip(SEEDS, seed_offsets):
                rec = by_key[(topo, s, arm_key)]
                if rec["certified"]:
                    cert_cnt += 1
                    ax1.scatter(c_idx + dx, y, s=16, marker="o", color=col, edgecolors="none", zorder=3)
                else:
                    ax1.scatter(c_idx + dx, y, s=17, marker="x", color=PALETTE["baseline_dark"], linewidths=0.85, zorder=3)
        # Right-side certified fraction? Put inside y-tick label to avoid overflowing right margin!

    y_labels = []
    for arm_key, arm_label, _ in ARMS_ORDERED:
        cnt = sum(1 for (t, _, _) in TOPO_ORDER for s in SEEDS if by_key[(t, s, arm_key)]["certified"])
        y_labels.append(f"{arm_label} ({cnt}/42)")
    ax1.set_yticks(list(range(len(ARMS_ORDERED))))
    ax1.set_yticklabels(list(reversed(y_labels)), fontsize=7.6)
    ax1.tick_params(axis="y", length=0)

    ax1.set_xticks(list(range(len(TOPO_ORDER))))
    ax1.set_xticklabels([alias for _, _, alias in TOPO_ORDER], fontsize=7.5)
    ax1.set_xlim(-0.55, len(TOPO_ORDER) - 0.45)
    ax1.set_ylim(-0.55, len(ARMS_ORDERED) - 0.35)
    ax1.set_xlabel("Generated rail–yard configuration (3 solver seeds per cell)", fontsize=8.0, labelpad=2.5)
    add_panel_label(ax1, "a", x=-0.27, y=1.18)

    # Compact top legend for Panel (a) status
    h_a = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["ink"], markersize=4.5, label="Audited complete (per seed)"),
        Line2D([0], [0], marker="x", color=PALETTE["baseline_dark"], linestyle="none", markersize=4.8, markeredgewidth=0.9, label="Not completed / prefix audited"),
    ]
    ax1.legend(handles=h_a, loc="upper right", bbox_to_anchor=(1.0, 1.38), ncol=2, fontsize=7.5, handletextpad=0.35, columnspacing=1.0)

    # ==================================================================
    # Panel (b): Paired WIP-vs-Completion Trade-Off (CSCO+-Casc minus CSCO-Casc)
    # ==================================================================
    ax2 = fig.add_subplot(gs[1])
    style_axes(ax2, grid_axis="both")
    ax2.axvline(0.0, color=PALETTE["ink"], lw=LW["ref"], ls="--", zorder=2)
    ax2.axhline(0.0, color=PALETTE["ink"], lw=LW["ref"], ls="--", zorder=2)

    # Plot individual paired seed observations (light) + configuration mean (solid bold), encoded by K shape
    n_pairs = 0
    n_wip_red = 0
    n_later = 0
    for topo, K_val, alias in TOPO_ORDER:
        mk = K_MARKER[K_val]
        dx_list, dy_list = [], []
        for s in SEEDS:
            a = by_key[(topo, s, "CSCO+-Cascade")]
            b = by_key[(topo, s, "CSCO-Cascade")]
            if a["certified"] and b["certified"]:
                dw = a["occupied_block_days"] - b["occupied_block_days"]
                dc = a["completion_days"] - b["completion_days"]
                dx_list.append(dw)
                dy_list.append(dc)
                n_pairs += 1
                if dw < 0:
                    n_wip_red += 1
                if dc > 0:
                    n_later += 1
                ax2.scatter(
                    dw, dc, s=16, marker=mk,
                    facecolor=PALETTE["csco_plus_fill"], edgecolor=PALETTE["csco_plus"],
                    linewidths=0.55, alpha=0.85, zorder=3,
                )
        if dx_list:
            mx, my = statistics.mean(dx_list), statistics.mean(dy_list)
            ax2.scatter(
                mx, my, s=34, marker=mk,
                facecolor=PALETTE["csco_plus"], edgecolor=PALETTE["ink"],
                linewidths=0.65, zorder=4,
            )
            # Annotate only the 3 most informative outlier configurations cleanly
            if alias in ("C5", "C12", "C14"):
                off = {"C5": (5, 4), "C12": (-22, 5), "C14": (-22, 9)}[alias]
                ax2.annotate(
                    alias, (mx, my), xytext=off, textcoords="offset points",
                    fontsize=7.3, color=PALETTE["ink"],
                )

    ax2.set_ylim(-1.14, 1.05)
    ax2.set_xlabel(r"Paired $\Delta$ integrated WIP, CSCO+-Casc $-$ CSCO-Casc (block-days)", fontsize=8.0)
    ax2.set_ylabel(r"Paired $\Delta C$ (d)", fontsize=8.0)
    add_panel_label(ax2, "b", x=-0.27, y=1.14)

    # Quadrant guide notes strictly clear of data points and dashed zero line
    ax2.text(-20.4, -1.06, "Lower WIP & faster", fontsize=6.9, color=PALETTE["csco_plus"], style="italic", ha="left", va="bottom")
    ax2.text(-20.4, 0.96, "Lower WIP, later finish", fontsize=6.9, color=PALETTE["secondary"], style="italic", ha="left", va="top")
    ax2.text(-0.5, -1.06, f"n = {n_pairs}/42 paired ({n_wip_red} lower WIP, {n_later} later)",
             fontsize=6.8, color=PALETTE["ink"], ha="right", va="bottom")

    # Separate K-shape + hollow/solid legend cleanly ABOVE Panel (b) (zero overlap with zero line!)
    h_k = [
        Line2D([0], [0], marker=K_MARKER[k], color="none", markerfacecolor=PALETTE["csco_plus"],
               markeredgecolor=PALETTE["ink"], markeredgewidth=0.6, markersize=4.3, label=f"K={k}")
        for k in (3, 4, 5, 6)
    ] + [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["csco_plus_fill"],
               markeredgecolor=PALETTE["csco_plus"], markeredgewidth=0.6, markersize=3.8, label="Seed pair"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["csco_plus"],
               markeredgecolor=PALETTE["ink"], markeredgewidth=0.65, markersize=4.6, label="Config. mean"),
    ]
    ax2.legend(handles=h_k, loc="lower right", bbox_to_anchor=(1.0, 1.03), ncol=6,
               fontsize=6.6, handletextpad=0.18, columnspacing=0.45)

    pdf_p, png_p = save_clean(fig, OUT_DIR, "fig09_transfer_tradeoff", dpi=300)
    print(f"Saved Fig. 9: {pdf_p} and {png_p} (n_pairs={n_pairs}, wip_red={n_wip_red}, later={n_later})")


if __name__ == "__main__":
    build()
