"""Build Fig. 2 : Physical Lower Bounds and Residual Gap Anatomy.

Exact IJPR interact.cls width: 143.40 mm x 82.00 mm (5.6455 in x 3.2283 in).
Reads ONLY sealed Panel E tight_physical_lower_bounds.json and unified Panel A panels_abc_summary.json.
"""
from __future__ import annotations

import json
import statistics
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
    FONT, LW, METHOD_STYLE, MM_TO_IN, PALETTE, WIDTH_IN,
    add_panel_label, apply_mpl_style, save_clean, style_axes,
)

LB_JSON = DATA / "panel_e_exact_bounds/tight_physical_lower_bounds.json"
ABC_JSON = DATA / "panels_abc_sanitized.json"


def build() -> None:
    apply_mpl_style()
    lb_doc = json.loads(LB_JSON.read_text())
    abc_doc = json.loads(ABC_JSON.read_text())

    # Extract exact L0..L6 in days from Panel E zero-float certificates
    levels_data = lb_doc.get("levels", lb_doc.get("physical_bounds", {}))
    # Support both Panel E dict schemas seamlessly
    level_order = [
        ("L0", "L0: Base DAG + calendar"),
        ("L1", "L1: + Fleet capacity"),
        ("L2", "L2: + Common-placement travel (Thm 1)"),
        ("L3", "L3: Single-basin stage DAG"),
        ("L4", "L4: + Stage calendars"),
        ("L5", "L5: + Stage crane workload"),
        ("L6", "L6: + Critical conflicts (Thm 2)"),
    ]
    lb_days = {}
    for code, _ in level_order:
        if code in levels_data:
            v = levels_data[code]
            if isinstance(v, dict):
                lb_days[code] = float(v["microseconds"]) / 86400e6 if "microseconds" in v else float(v["days"])
            else:
                lb_days[code] = float(v) / 86400e6
    if not lb_days and "summary" in lb_doc:
        for code, _ in level_order:
            lb_days[code] = float(lb_doc["summary"][code]["days"])

    l6_d = lb_days["L6"]

    # Extract unified Panel A 8-seed mean & range for core policies (strictly audited complete chains)
    panel_a = [r for r in abc_doc["records"] if r["panel"] == "runs_panel_a" and r["certified"]]
    pol_order = ["PR", "LEGACY_BEAM", "CSCO", "CSCO_CAP50", "CSCO_PGB+", "CSCO+", "CSCO_PGB++", "CSCO++"]
    pol_stats = []
    for pol in pol_order:
        vals = [r["metrics"]["nodes_days"]["N8"] for r in panel_a if r["policy"] == pol and r["metrics"].get("nodes_days", {}).get("N8") is not None]
        if vals:
            res = [v - l6_d for v in vals]
            pol_stats.append((pol, len(vals), statistics.mean(res), min(res), max(res), statistics.mean(vals)))

    fig = plt.figure(figsize=(WIDTH_IN, 90.0 * MM_TO_IN))
    gs = gridspec.GridSpec(
        2, 1, figure=fig,
        height_ratios=[35, 36],
        left=0.345, right=0.965, top=0.925, bottom=0.115, hspace=0.42,
    )

    # ==================================================================
    # Panel (a): Complementary Physical Lower Bounds L0–L6 (NOT falsely additive!)
    # ==================================================================
    ax1 = fig.add_subplot(gs[0])
    style_axes(ax1, grid_axis="x")
    ax1.axvline(l6_d, color=PALETTE["bound"], lw=0.75, ls="--", zorder=1)
    # Subtle horizontal separator between workload family (L0–L2) and single-basin stage family (L3–L6)
    ax1.axhline(3.5, color=PALETTE["grid"], lw=0.85, ls=":", zorder=1)

    for idx, (code, label) in enumerate(level_order):
        y = len(level_order) - 1 - idx
        val = lb_days[code]
        is_stage = idx >= 3
        ax1.hlines(y, 175.0, val, color=PALETTE["bound_fill"] if is_stage else PALETTE["baseline_fill"], lw=3.0, zorder=2)
        ax1.scatter(
            val, y, s=30 if code == "L6" else 22,
            marker="s" if is_stage else "o",
            facecolor=PALETTE["bound"] if is_stage else PALETTE["white"],
            edgecolor=PALETTE["bound"], linewidths=1.0, zorder=4,
        )
        if code == "L3":
            # Place L3 value left of marker so L6 vertical dashed reference never crosses the text
            ax1.text(val - 4.0, y, f"{val:.2f} d", fontsize=7.3, color=PALETTE["bound"],
                     va="center", ha="right")
        else:
            ax1.text(val + 3.8, y, f"{val:.2f} d", fontsize=7.3, color=PALETTE["bound"] if is_stage else PALETTE["ink"],
                     va="center", ha="left", fontweight="bold" if code == "L6" else "normal")

    ax1.set_yticks(list(range(len(level_order))))
    ax1.set_yticklabels([lbl for _, lbl in reversed(level_order)], fontsize=7.3)
    ax1.set_xlim(175.0, 425.0)
    ax1.set_ylim(-0.6, len(level_order) - 0.4)
    ax1.set_xlabel("Certified physical lower bound on programme completion (d)", fontsize=8.0, labelpad=2.0)
    add_panel_label(ax1, "a", x=-0.42, y=1.06)

    # Subtle family annotations placed cleanly in open interior whitespace (zero overlap with values)
    ax1.text(365.0, 5.2, "Fleet-workload family (L0–L2)",
             fontsize=7.0, color=PALETTE["secondary"], ha="right", va="center", style="italic")
    ax1.text(280.0, 1.5, "Single-basin stage family (L3–L6)",
             fontsize=7.0, color=PALETTE["bound"], ha="center", va="center", style="italic")

    # ==================================================================
    # Panel (b): Matched Full-Horizon Residual Gap C - L6 (d), Unified Panel A
    # ==================================================================
    ax2 = fig.add_subplot(gs[1])
    style_axes(ax2, grid_axis="x")
    ax2.axvline(0.0, color=PALETTE["bound"], lw=LW["ref"], ls="--", zorder=2)

    y_labels_b = []
    for idx, (pol, n_c, mean_r, min_r, max_r, mean_c) in enumerate(pol_stats):
        y = len(pol_stats) - 1 - idx
        col, mk, _, disp = METHOD_STYLE[pol]
        # Zero-to-mean subtle stem + exact observed [min, max] range bar across seeds
        ax2.hlines(y, 0.0, mean_r, color=PALETTE["grid"], lw=0.85, zorder=2)
        ax2.hlines(y, min_r, max_r, color=col, lw=1.6, zorder=3)
        if mk in ("+", "x"):
            ax2.scatter(mean_r, y, s=34, marker=mk, color=col, linewidths=1.35, zorder=4)
        else:
            ax2.scatter(mean_r, y, s=28, marker=mk, facecolor=col, edgecolor=PALETTE["ink"], linewidths=0.55, zorder=4)
        pct_gap = 100.0 * mean_r / l6_d
        ax2.text(max_r + 1.8, y, f"+{mean_r:.1f} d ({pct_gap:.1f}%)", fontsize=7.2, color=PALETTE["ink"], va="center", ha="left")
        y_labels_b.append(f"{disp} (n={n_c})")

    ax2.set_yticks(list(range(len(pol_stats))))
    ax2.set_yticklabels(list(reversed(y_labels_b)), fontsize=7.4)
    max_x_b = max(x[4] for x in pol_stats) + 26.0
    ax2.set_xlim(-2.0, max_x_b)
    ax2.set_ylim(-0.6, len(pol_stats) - 0.4)
    ax2.set_xlabel(rf"Matched residual gap above certified $L_6 = {l6_d:.2f}\,\mathrm{{d}}$, mean & observed range (d)", fontsize=8.0, labelpad=2.0)
    add_panel_label(ax2, "b", x=-0.42, y=1.06)

    pdf_p, png_p = save_clean(fig, OUT_DIR, "fig02_bounds_residual", dpi=300)
    print(f"Saved Fig. 2: {pdf_p} and {png_p}")


if __name__ == "__main__":
    build()
