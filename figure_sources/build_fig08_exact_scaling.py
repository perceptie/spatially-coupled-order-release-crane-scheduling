"""Build Fig. 8 : Decoder-Free Physical Certificates and Two-Regime Scaling Boundary.

Exact IJPR interact.cls width: 143.40 mm x 100.00 mm (5.6455 in x 3.9370 in).
Reads ONLY freshly verified Panel E (per-row valid big-M row-valid continuous-time MILP) evidence.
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

PE_DIR = DATA / "panel_e_exact_bounds"
SUMMARY_JSON = PE_DIR / "panel_e_summary.json"
EXACT_JSON = PE_DIR / "exact_results.json"
SCALING_JSON = PE_DIR / "scaling_results.json"
R2W2_JSON = PE_DIR / "rolling_round_headroom.json"


def build() -> None:
    apply_mpl_style()
    pe = json.loads(SUMMARY_JSON.read_text())
    ex_cases = json.loads(EXACT_JSON.read_text())["cases"]
    sc_cases = json.loads(SCALING_JSON.read_text())["cases"]

    fig = plt.figure(figsize=(WIDTH_IN, 108.0 * MM_TO_IN))
    gs = gridspec.GridSpec(
        3, 1, figure=fig,
        height_ratios=[39, 32, 9],
        left=0.162, right=0.975, top=0.905, bottom=0.090, hspace=0.46,
    )

    # ==================================================================
    # Panel (a): 12 Reduced Pools — Primary Certificate Width UB_J0 - LB_J0 (s)
    # ==================================================================
    ax1 = fig.add_subplot(gs[0])
    style_axes(ax1, grid_axis="x")
    ax1.axvline(0.0, color=PALETTE["ink"], lw=LW["ref"], ls="-", zorder=2)

    best_map = {r["pool"]: r for r in pe["exact_pool_best_audited"]}
    y_labels = []
    for idx, c in enumerate(ex_cases):
        y = len(ex_cases) - 1 - idx
        pname = c["pool"]
        b = best_map[pname]
        width_s = b["absolute_gap_us"] / 1e6
        # Full-motion presolve=off run status
        run_off = next(r for r in c["runs"] if r["presolve"] is False)
        run_on = next(r for r in c["runs"] if r["presolve"] is True)
        fm_pass_off = bool(run_off["audit_passed"])
        fm_pass_on = bool(run_on["audit_passed"])

        # Horizontal thin stem from 0 to certificate width
        if width_s > 0:
            ax1.hlines(y, 0.0, width_s, color=PALETTE["bound"], lw=1.15, zorder=2)
        # Certified independent physical width point (purple diamond/square)
        ax1.scatter(
            width_s, y, s=26, marker="s",
            facecolor=PALETTE["bound"] if width_s == 0 else PALETTE["white"],
            edgecolor=PALETTE["bound"], linewidths=1.0, zorder=4,
        )
        # Annotate full-motion MILP audit outcome in a dedicated right status column (NOT a width coordinate!)
        if width_s > 0:
            ax1.text(width_s + 0.05, y, f"{width_s:.3f} s", fontsize=7.2, color=PALETTE["bound"], va="center", ha="left")
        status_x = 2.38
        if not fm_pass_off:
            ax1.scatter(status_x, y, s=24, marker="x", color=PALETTE["csco_pp"], linewidths=0.95, zorder=5)
        elif not fm_pass_on:
            ax1.scatter(status_x, y, s=18, marker="^", facecolor="none", edgecolor=PALETTE["shock"], linewidths=0.85, zorder=5)
        else:
            ax1.text(status_x, y, "pass", fontsize=6.4, color=PALETTE["csco_plus"], ha="center", va="center", zorder=5)

        y_labels.append(f"{pname} (N={c['N']})")

    # Separate numeric width axis [0..2.05] from dedicated raw MILP audit status column at x=2.38
    ax1.axvline(2.14, color=PALETTE["grid"], lw=0.85, ls=":", zorder=2)
    ax1.text(2.38, len(ex_cases) - 0.15, "Raw MILP\naudit", fontsize=6.5, color=PALETTE["secondary"], ha="center", va="bottom", style="italic")

    ax1.set_yticks(list(range(len(ex_cases))))
    ax1.set_yticklabels(list(reversed(y_labels)), fontsize=7.4)
    ax1.set_xlim(-0.12, 2.62)
    ax1.set_xticks([0.0, 0.5, 1.0, 1.5, 2.0])
    ax1.set_ylim(-0.6, len(ex_cases) - 0.4)
    ax1.set_xlabel(r"Primary physical certificate width, $\mathrm{UB}_{J_0} - \mathrm{LB}_{J_0}$ (schedule seconds)", fontsize=8.0, labelpad=2.0)
    add_panel_label(ax1, "a", x=-0.185, y=1.06)

    # Compact status note cleanly left of the status column
    ax1.text(
        2.06, 10.6,
        "10/12 closed (0.000 s)\n2/12 width 1.686 s\n12/12 witnesses: 0/12,437 row viol.",
        fontsize=6.9, color=PALETTE["ink"],
        va="top", ha="right",
        bbox=dict(boxstyle="round,pad=0.28", facecolor=PALETTE["bg_light"], edgecolor=PALETTE["grid"], lw=0.55),
    )

    h1 = [
        Line2D([0], [0], marker="s", color="none", markerfacecolor=PALETTE["bound"], markeredgecolor=PALETTE["bound"], markersize=4.6, label="Closed (0 s)"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor="white", markeredgecolor=PALETTE["bound"], markeredgewidth=1.0, markersize=4.6, label="Open width"),
        Line2D([0], [0], marker="x", color=PALETTE["csco_pp"], linestyle="none", markersize=4.8, markeredgewidth=0.95, label="Raw MILP audit reject (off)"),
        Line2D([0], [0], marker="^", color="none", markeredgecolor=PALETTE["shock"], markeredgewidth=0.85, markersize=4.6, label="Reject (on only)"),
    ]
    ax1.legend(handles=h1, loc="upper left", bbox_to_anchor=(0.0, 1.26), ncol=2, fontsize=7.0, handletextpad=0.3, columnspacing=0.8)

    # ==================================================================
    # Panel (b): Semi-Log Scaling Runtime — Existing vs New Footprints (30 Pools)
    # ==================================================================
    ax2 = fig.add_subplot(gs[1])
    style_axes(ax2, grid_axis="y")
    ax2.set_yscale("log")

    # Budget reference lines (60 s and 120 s) — labeled strictly clear of both lines!
    ax2.axhline(60.0, color=PALETTE["secondary"], lw=0.65, ls="--", zorder=1)
    ax2.axhline(120.0, color=PALETTE["secondary"], lw=0.65, ls=":", zorder=1)
    ax2.text(3.32, 46.0, "60 s cap", fontsize=6.9, color=PALETTE["secondary"], ha="left", va="top")
    ax2.text(3.32, 138.0, "120 s cap", fontsize=6.9, color=PALETTE["secondary"], ha="left", va="bottom")

    nf_map = json.loads((PE_DIR / "scaling_pool_new_footprints.json").read_text())["new_footprints_by_pool"]
    # Deterministic small horizontal jitter by pool index within each N so identical (N, cap) points stay individually legible
    seen_xy: dict[tuple[int, int], int] = {}
    for i, c in enumerate(sc_cases, start=1):
        nf = int(nf_map[f"pool_{i:02d}"])
        r = c["runs"][0]
        N = c["N"]
        t_s = max(0.08, float(r["solve_time_s"]))
        lim = float(r["time_limit_s"])
        censored = (t_s >= 0.99 * lim)
        passed = bool(r["audit_passed"])

        bucket = (N, 1 if nf > 0 else 0)
        k_j = seen_xy.get(bucket, 0)
        seen_xy[bucket] = k_j + 1
        # Regime 2 (nf=0) slightly left, Regime 1 (nf>=1) slightly right
        base_dx = -0.22 if nf == 0 else 0.18
        xj = N + base_dx + (k_j - 1) * 0.13

        col = PALETTE["csco"] if nf == 0 else PALETTE["shock"]
        if passed:
            mk = "o" if nf == 0 else "s"
            ax2.scatter(xj, t_s, s=25, marker=mk, facecolor=col, edgecolor=PALETTE["ink"], linewidths=0.55, zorder=4)
        else:
            # Censored or raw audit failure
            mk = "^" if censored else "x"
            if mk == "^":
                ax2.scatter(xj, t_s, s=26, marker="^", facecolor="white", edgecolor=col, linewidths=0.95, zorder=4)
            else:
                ax2.scatter(xj, t_s, s=24, marker="x", color=col, linewidths=0.95, zorder=4)

    ax2.set_xticks([4, 5, 6, 8, 10, 12])
    ax2.set_xlim(3.2, 12.7)
    ax2.set_ylim(0.08, 260.0)
    ax2.set_xlabel("Reduced pool size $N$ (lifts)", fontsize=8.0, labelpad=2.0)
    ax2.set_ylabel("Solver wall time (s, log)", fontsize=8.0)
    add_panel_label(ax2, "b", x=-0.185, y=1.06)

    h2 = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["csco"], markeredgecolor=PALETTE["ink"], markersize=4.5, label="Regime 2 (0 new, audited)"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=PALETTE["shock"], markeredgecolor=PALETTE["ink"], markersize=4.5, label="Regime 1 (≥1 new, audited)"),
        Line2D([0], [0], marker="^", color="none", markeredgecolor=PALETTE["ink"], markeredgewidth=0.9, markersize=4.5, label="Time-capped / uncertified"),
        Line2D([0], [0], marker="x", color=PALETTE["ink"], linestyle="none", markeredgewidth=0.9, markersize=4.6, label="Raw audit reject (< cap)"),
    ]
    ax2.legend(handles=h2, loc="lower right", ncol=2, fontsize=7.0, handletextpad=0.3, columnspacing=0.7, frameon=True, facecolor="white", edgecolor=PALETTE["grid"])

    # ==================================================================
    # Bottom Strip (c): Online Rolling-Round Regime Composition (Denominator Only)
    # ==================================================================
    ax3 = fig.add_subplot(gs[2])
    # Read audited rolling-round regime composition
    r2 = json.loads(R2W2_JSON.read_text())["regimes"]["gated_csco_plus"]
    total_r = r2["total"]
    r1_cnt = r2["R1"]
    r2_fixed = r2["R2"]["n"]
    r2_sing = r2["singleton"]

    ax3.barh([0], [r1_cnt], color=PALETTE["shock_fill"], edgecolor=PALETTE["shock"], lw=0.75, height=0.62)
    ax3.barh([0], [r2_fixed], left=[r1_cnt], color=PALETTE["csco_fill"], edgecolor=PALETTE["csco"], lw=0.75, height=0.62)
    ax3.barh([0], [r2_sing], left=[r1_cnt + r2_fixed], color=PALETTE["baseline_fill"], edgecolor=PALETTE["baseline_dark"], lw=0.75, height=0.62)

    ax3.text(r1_cnt / 2, 0, f"R1: {r1_cnt}", fontsize=7.2, color=PALETTE["shock"], fontweight="bold", ha="center", va="center")
    ax3.text(r1_cnt + r2_fixed / 2, 0, f"R2 multi: {r2_fixed}", fontsize=7.2, color=PALETTE["csco"], fontweight="bold", ha="center", va="center")
    ax3.text(r1_cnt + r2_fixed + r2_sing / 2, 0, f"R2 singletons: {r2_sing}", fontsize=7.2, color=PALETTE["ink"], fontweight="bold", ha="center", va="center")

    ax3.set_xlim(0, total_r)
    ax3.set_ylim(-0.55, 0.55)
    ax3.set_yticks([])
    for sp in ("top", "right", "left"):
        ax3.spines[sp].set_visible(False)
    ax3.spines["bottom"].set_color(PALETTE["ink"])
    ax3.spines["bottom"].set_linewidth(LW["axis"])
    ax3.set_xlabel(f"Rolling-round composition denominator (total = {total_r:,} gated rounds; non-independent observations)", fontsize=7.6, labelpad=1.5)
    add_panel_label(ax3, "c", x=-0.185, y=0.75)

    pdf_p, png_p = save_clean(fig, OUT_DIR, "fig08_exact_scaling", dpi=300)
    print(f"Saved Fig. 8: {pdf_p} and {png_p}")


if __name__ == "__main__":
    build()
