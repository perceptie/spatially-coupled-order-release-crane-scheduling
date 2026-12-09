"""Build Fig. 4 : Full-Horizon Paired Effects and Yard-Hoarding Mechanism.

Exact IJPR interact.cls width: 143.40 mm x 96.00 mm (5.6455 in x 3.7795 in).
Reads ONLY unified Panel A audited records (evidence/ijpr_20261206/panels_abc_summary.json).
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
    FONT, LW, METHOD_STYLE, MM_TO_IN, PALETTE, WIDTH_IN,
    add_panel_label, apply_mpl_style, save_clean, style_axes,
)

ABC_JSON = DATA / "panels_abc_sanitized.json"
DEV_SEEDS = [17, 42, 73, 101, 202]
HELD_SEEDS = [303, 404, 505]
ALL_SEEDS = DEV_SEEDS + HELD_SEEDS


def build() -> None:
    apply_mpl_style()
    abc = json.loads(ABC_JSON.read_text())
    recs = {(r["policy"], r["seed"]): r for r in abc["records"] if r["panel"] == "runs_panel_a" and r["certified"]}

    fig = plt.figure(figsize=(WIDTH_IN, 102.0 * MM_TO_IN))
    gs = gridspec.GridSpec(
        2, 1, figure=fig,
        height_ratios=[39, 39],
        left=0.145, right=0.975, top=0.895, bottom=0.105, hspace=0.38,
    )

    # ==================================================================
    # Panel (a): Seed-Level Paired Terminal Makespan Effects ΔC (d)
    # ==================================================================
    ax1 = fig.add_subplot(gs[0])
    style_axes(ax1, grid_axis="x")
    ax1.axvline(0.0, color=PALETTE["ink"], lw=LW["ref"], ls="--", zorder=2)
    # Cohort divider between dev (5 seeds) and held-out (3 seeds)
    ax1.axhline(2.5, color=PALETTE["grid"], lw=0.85, ls=":", zorder=1)

    contrasts = [
        ("CSCO+",  "CSCO",  PALETTE["csco_plus"], "s", +0.16, r"CSCO+ $-$ CSCO"),
        ("CSCO++", "CSCO",  PALETTE["csco_pp"],   "D", -0.16, r"CSCO++ $-$ CSCO"),
    ]
    all_dx = []
    for idx, s in enumerate(ALL_SEEDS):
        y = len(ALL_SEEDS) - 1 - idx
        is_dev = s in DEV_SEEDS
        for p_a, p_b, col, mk, dy, _ in contrasts:
            if (p_a, s) in recs and (p_b, s) in recs:
                ca = recs[(p_a, s)]["metrics"]["nodes_days"]["N8"]
                cb = recs[(p_b, s)]["metrics"]["nodes_days"]["N8"]
                dx = ca - cb
                all_dx.append(dx)
                ax1.hlines(y + dy, 0.0, dx, color=col, lw=0.85, alpha=0.65, zorder=2)
                ax1.scatter(
                    dx, y + dy, s=28, marker=mk,
                    facecolor=col if is_dev else "white",
                    edgecolor=col if not is_dev else PALETTE["ink"],
                    linewidths=0.95 if not is_dev else 0.55,
                    zorder=4,
                )

    ax1.set_yticks(list(range(len(ALL_SEEDS))))
    ax1.set_yticklabels([f"s{s}" for s in reversed(ALL_SEEDS)], fontsize=7.6)
    xmin = min(all_dx + [-5.0]) - 2.0
    xmax = max(all_dx + [0.0]) + 6.2
    ax1.set_xlim(xmin, xmax)
    ax1.set_ylim(-0.6, len(ALL_SEEDS) - 0.4)
    ax1.set_xlabel(r"Paired terminal makespan shift $\Delta C$ (d; negative = faster)", fontsize=8.0, labelpad=2.0)
    add_panel_label(ax1, "a", x=-0.165, y=1.06)

    # Place cohort guide labels strictly to the right of x=0 (zero stem overlap)
    ax1.text(0.45, 5.5, "Dev starts\n(solid)", fontsize=7.0, color=PALETTE["secondary"], ha="left", va="center", style="italic")
    ax1.text(0.45, 0.9, "Held-out starts\n(hollow)", fontsize=7.0, color=PALETTE["secondary"], ha="left", va="center", style="italic")
    # Mark unpaired s303 CSCO++ Batch-8 exhaustion transparently
    ax1.text(0.45, 2.0 - 0.16, "CSCO++: B8 exh.", fontsize=6.6, color=PALETTE["csco_pp"], ha="left", va="center", style="italic")

    h1 = [
        Line2D([0], [0], marker="s", color="none", markerfacecolor=PALETTE["csco_plus"], markeredgecolor=PALETTE["ink"], markersize=4.8, label=r"CSCO+ $-$ CSCO"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=PALETTE["csco_pp"], markeredgecolor=PALETTE["ink"], markersize=4.8, label=r"CSCO++ $-$ CSCO"),
    ]
    ax1.legend(handles=h1, loc="upper right", bbox_to_anchor=(1.0, 1.24), ncol=2, fontsize=7.5, handletextpad=0.35, columnspacing=1.0)

    # ==================================================================
    # Panel (b): Seed-Level Yard-Hoarding Count (>50 d Excess-Dwell Blocks)
    # ==================================================================
    ax2 = fig.add_subplot(gs[1])
    style_axes(ax2, grid_axis="x")
    ax2.axhline(2.5, color=PALETTE["grid"], lw=0.85, ls=":", zorder=1)

    hoard_pols = ["CSCO", "CSCO+", "CSCO++"]
    max_cnt = 5
    for idx, s in enumerate(ALL_SEEDS):
        y = len(ALL_SEEDS) - 1 - idx
        is_dev = s in DEV_SEEDS
        pts = []
        for pol in hoard_pols:
            if (pol, s) in recs:
                c50 = recs[(pol, s)]["metrics"]["dwell"]["count_gt50"]
                if c50 is not None:
                    pts.append((pol, c50))
                    max_cnt = max(max_cnt, c50)
        if len(pts) >= 2:
            xs_line = [p[1] for p in pts]
            ax2.hlines(y, min(xs_line), max(xs_line), color=PALETTE["baseline"], lw=0.95, zorder=2)
        # Split coincident zero-count markers symmetrically (+/-0.24) with crisp daylight; keep distinct x-values centered
        counts_by_val: dict[int, list[str]] = {}
        for pol, c50 in pts:
            counts_by_val.setdefault(c50, []).append(pol)
        for pol, c50 in pts:
            col, mk, _, _ = METHOD_STYLE[pol]
            peers = counts_by_val[c50]
            if len(peers) == 2:
                dy = +0.26 if peers.index(pol) == 0 else -0.26
                sz = 12
            elif len(peers) >= 3:
                dy = (+0.30, 0.0, -0.30)[peers.index(pol)]
                sz = 11
            else:
                dy = 0.0
                sz = 18
            ax2.scatter(
                c50, y + dy, s=sz, marker=mk,
                facecolor=col if is_dev else "white",
                edgecolor=col if not is_dev else PALETTE["ink"],
                linewidths=0.80 if not is_dev else 0.45,
                zorder=4,
            )

    ax2.set_yticks(list(range(len(ALL_SEEDS))))
    ax2.set_yticklabels([f"s{s}" for s in reversed(ALL_SEEDS)], fontsize=7.6)
    ax2.set_xlim(-1.0, max_cnt + 4.0)
    ax2.set_ylim(-0.72, len(ALL_SEEDS) - 0.28)
    ax2.set_xlabel("Blocks exceeding 50 d excess yard dwell per complete chain (count)", fontsize=8.0, labelpad=2.0)
    add_panel_label(ax2, "b", x=-0.165, y=1.06)

    h2 = [
        Line2D([0], [0], marker=METHOD_STYLE[p][1], color="none", markerfacecolor=METHOD_STYLE[p][0],
               markeredgecolor=PALETTE["ink"], markersize=4.8, label=METHOD_STYLE[p][3])
        for p in hoard_pols
    ]
    ax2.legend(handles=h2, loc="upper right", bbox_to_anchor=(1.0, 1.02), ncol=3, fontsize=7.5, handletextpad=0.3, columnspacing=0.9)

    pdf_p, png_p = save_clean(fig, OUT_DIR, "fig04_paired_hoarding", dpi=300)
    print(f"Saved Fig. 4: {pdf_p} and {png_p}")


if __name__ == "__main__":
    build()
