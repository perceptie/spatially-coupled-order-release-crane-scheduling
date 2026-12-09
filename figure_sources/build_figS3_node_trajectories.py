"""Build Fig. S3: Full Eight-Configuration Node Trajectories and Unconfounded Search-Depth Matrix.

Exact IJPR interact.cls width: 143.40 mm x 94.00 mm (5.6455 in x 3.7008 in).
Reads ONLY sealed Panel E L6 stage bounds and unified Panel A audited records.
"""
from __future__ import annotations

import json
import statistics
import sys
from pathlib import Path

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
DATA = REPO / "data"
OUT_DIR = REPO / "figures_rebuilt"
sys.path.insert(0, str(HERE))
from ijpr_style import (
    FONT, LW, METHOD_STYLE, MM_TO_IN, PALETTE, WIDTH_IN,
    add_panel_label, apply_mpl_style, save_clean, style_axes,
)

ABC_JSON = DATA / "panels_abc_sanitized.json"
LB_JSON = DATA / "panel_e_exact_bounds/tight_physical_lower_bounds.json"
NODES = [f"N{i}" for i in range(1, 9)]
ALL_SEEDS = [17, 42, 73, 101, 202, 303, 404, 505]


def build() -> None:
    apply_mpl_style()
    abc = json.loads(ABC_JSON.read_text())
    lb_doc = json.loads(LB_JSON.read_text())

    recs = {(r["policy"], r["seed"]): r for r in abc["records"] if r["panel"] == "runs_panel_a" and r["certified"]}
    # Certified stage lower bounds C_1..C_8 in days
    stage_lb = [float(s["bound"]["microseconds"]) / 86400e6 for s in lb_doc["L6_stages"]]

    fig = plt.figure(figsize=(WIDTH_IN, 94.0 * MM_TO_IN))
    gs = gridspec.GridSpec(
        2, 1, figure=fig,
        height_ratios=[36, 38],
        left=0.14, right=0.92, top=0.92, bottom=0.09, hspace=0.40,
    )

    # Panel (a): N1..N8 mean completion curves vs certified L6 stage bounds
    ax1 = fig.add_subplot(gs[0])
    style_axes(ax1, grid_axis="y")
    xs = list(range(1, 9))
    ax1.plot(xs, stage_lb, color=PALETTE["bound"], lw=1.35, ls="--", marker="s", markersize=3.8, label="Certified stage LB", zorder=5)

    for pol in ["PR", "LEGACY_BEAM", "CSCO", "CSCO_PGB++", "CSCO+", "CSCO++"]:
        vals_per_node = []
        ok = True
        for n in NODES:
            vs = [recs[(pol, s)]["metrics"]["nodes_days"][n] for s in ALL_SEEDS if (pol, s) in recs]
            if not vs:
                ok = False
                break
            vals_per_node.append(statistics.mean(vs))
        if ok:
            col, mk, ls, disp = METHOD_STYLE[pol]
            ax1.plot(xs, vals_per_node, color=col, lw=LW["data"], ls=ls, marker=mk, markersize=3.8, label=disp, zorder=4)

    ax1.set_xticks(xs)
    ax1.set_xticklabels(NODES, fontsize=7.6)
    ax1.set_ylabel("Mean milestone (d)", fontsize=8.0)
    ax1.legend(loc="upper left", ncol=2, fontsize=7.0, handlelength=1.8, columnspacing=0.9, frameon=True, facecolor="white", edgecolor=PALETTE["grid"])
    add_panel_label(ax1, "a", x=-0.16, y=1.06)

    # Panel (b): Unconfounded Mode 3 node-by-node heatmap (CSCO++ minus CSCO_PGB++, days)
    ax2 = fig.add_subplot(gs[1])
    mat = np.full((len(ALL_SEEDS), 8), np.nan)
    for i, s in enumerate(ALL_SEEDS):
        if ("CSCO++", s) in recs and ("CSCO_PGB++", s) in recs:
            for j, n in enumerate(NODES):
                mat[i, j] = recs[("CSCO++", s)]["metrics"]["nodes_days"][n] - recs[("CSCO_PGB++", s)]["metrics"]["nodes_days"][n]

    vmax = float(np.nanmax(np.abs(mat))) if not np.all(np.isnan(mat)) else 5.0
    vmax = max(vmax, 2.0)
    im = ax2.imshow(mat, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    for i, s in enumerate(ALL_SEEDS):
        if all(np.isnan(mat[i, j]) for j in range(8)):
            note = "PGB++ exhausted in B8 (unpaired)" if ("CSCO_PGB++", s) not in recs else "CSCO++ exhausted in B8 (unpaired)"
            ax2.text(3.5, i, note, ha="center", va="center", fontsize=6.9, color=PALETTE["secondary"], style="italic")
        else:
            for j in range(8):
                if not np.isnan(mat[i, j]):
                    val = mat[i, j]
                    txt_col = "white" if abs(val) > 0.58 * vmax else PALETTE["ink"]
                    ax2.text(j, i, f"{val:+.1f}", ha="center", va="center", fontsize=6.8, color=txt_col)
    ax2.axhline(4.5, color=PALETTE["ink"], lw=1.0, ls="--")
    ax2.set_yticks(list(range(len(ALL_SEEDS))))
    ax2.set_yticklabels([f"s{s}" for s in ALL_SEEDS], fontsize=7.5)
    ax2.set_xticks(list(range(8)))
    ax2.set_xticklabels(NODES, fontsize=7.6)
    ax2.set_xlabel(r"Unconfounded Mode 3 node difference, CSCO++ $-$ PGB++ (d; negative = LNS faster)", fontsize=7.8, labelpad=2.5)
    for sp in ax2.spines.values():
        sp.set_color(PALETTE["ink"])
        sp.set_linewidth(0.55)
    cbar = fig.colorbar(im, ax=ax2, fraction=0.028, pad=0.02)
    cbar.set_label(r"$\Delta$ (d)", fontsize=7.5)
    cbar.ax.tick_params(labelsize=7.0)
    add_panel_label(ax2, "b", x=-0.16, y=1.06)

    pdf_p, png_p = save_clean(fig, OUT_DIR, "figS3_node_trajectories", dpi=300)
    print(f"Saved Fig. S3: {pdf_p} and {png_p}")


if __name__ == "__main__":
    build()
