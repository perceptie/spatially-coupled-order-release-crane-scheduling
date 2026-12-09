"""Build Fig. S4: Compound Shock S3 Propagation Dynamics and Compound Interaction.

Exact IJPR interact.cls width: 143.40 mm x 94.00 mm (5.6455 in x 3.7008 in).
Reads ONLY freshly audited Panel C (S1, S2, S3) and matched Panel A (S0) records.
"""
from __future__ import annotations

import bisect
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
    FONT, LW, METHOD_STYLE, MM_TO_IN, PALETTE, WIDTH_IN,
    add_panel_label, apply_mpl_style, save_clean, style_axes,
)

ABC_JSON = DATA / "panels_abc_sanitized.json"
ONSET_DAY = 210.0
POLICIES = ["PR", "LEGACY_BEAM", "CSCO", "CSCO_PGB++", "CSCO++"]


def step_eval(curve: list[list[float]], t_val: float) -> float:
    if not curve:
        return 0.0
    ts = [p[0] for p in curve]
    idx = bisect.bisect_right(ts, t_val) - 1
    return 0.0 if idx < 0 else float(curve[idx][1])


def scatter_peak(ax, x_val: float, y_val: float, mk: str, col: str) -> None:
    if mk in ("+", "x", "1", "2", "3", "4"):
        ax.scatter([x_val], [y_val], s=32, marker=mk, color=col, linewidths=1.35, zorder=5)
    else:
        ax.scatter([x_val], [y_val], s=22, marker=mk, facecolor=col, edgecolor=PALETTE["ink"], linewidths=0.45, zorder=5)


def build() -> None:
    apply_mpl_style()
    abc = json.loads(ABC_JSON.read_text())
    by_s0 = {
        (r["policy"], r["seed"]): r
        for r in abc["records"]
        if r["panel"] == "runs_panel_a" and r.get("complete") and r.get("certified")
    }
    by_sc = {
        (r["scenario"], r["policy"], r["seed"]): r
        for r in abc["records"]
        if r["panel"] == "runs_panel_c" and r.get("complete") and r.get("certified") and r.get("disruption_verified")
    }

    taus = sorted(set(
        [round(-5.0 + 0.5 * k, 2) for k in range(0, 11)]
        + [round(0.25 * k, 2) for k in range(0, 281)]
        + [round(70.0 + 1.0 * k, 2) for k in range(1, 250)]
    ))

    fig = plt.figure(figsize=(WIDTH_IN, 94.0 * MM_TO_IN))
    gs = gridspec.GridSpec(
        2, 1, figure=fig,
        height_ratios=[46, 36],
        left=0.220, right=0.975, top=0.895, bottom=0.095, hspace=0.40,
    )

    # Panel (a): Compound S3 event-time lift-progress deficit step curves
    ax1 = fig.add_subplot(gs[0])
    style_axes(ax1, grid_axis="y")
    ax1.axhline(0.0, color=PALETTE["ink"], lw=LW["ref"], ls="-", zorder=2)
    ax1.axvline(0.0, color=PALETTE["shock"], lw=0.85, ls="--", zorder=3)
    ax1.axvspan(0.0, 5.0, color=PALETTE["shock_fill"], alpha=0.70, zorder=1)
    ax1.text(7.5, 0.95, "Nominal 5-day arrival-floor window (0–5 d)",
             transform=ax1.get_xaxis_transform(),
             fontsize=6.9, color=PALETTE["shock"], va="top", ha="left", style="italic")

    for pol in ["PR", "LEGACY_BEAM", "CSCO", "CSCO++"]:
        col, mk, ls, disp = METHOD_STYLE[pol]
        paired = [s for (sc, p, s) in by_sc if sc == "S3_compound" and p == pol and (p, s) in by_s0]
        if not paired:
            continue
        max_d = max(
            max(by_s0[(pol, s)]["metrics"]["nodes_days"]["N8"], by_sc[("S3_compound", pol, s)]["metrics"]["nodes_days"]["N8"])
            for s in paired
        )
        v_taus = [t for t in taus if t <= (max_d - ONSET_DAY) + 2.0]
        md = [
            statistics.mean(
                step_eval(by_sc[("S3_compound", pol, s)]["metrics"]["lift_progress_curve"], ONSET_DAY + tau)
                - step_eval(by_s0[(pol, s)]["metrics"]["lift_progress_curve"], ONSET_DAY + tau)
                for s in paired
            )
            for tau in v_taus
        ]
        ax1.step(v_taus, md, where="post", color=col, lw=LW["data"], ls=ls, zorder=4)
        i_min = min(range(len(md)), key=lambda i: md[i])
        scatter_peak(ax1, v_taus[i_min], md[i_min], mk, col)

    ax1.set_xlim(-6.0, 300.0)
    ax1.set_ylim(-106.0, 42.0)
    ax1.set_yticks([-100, -50, 0, 25])
    ax1.set_xlabel(r"Event time relative to blind onset, $\tau = t - T_{\mathrm{shock}}$ (d)", fontsize=7.9, labelpad=2.0)
    ax1.set_ylabel(r"Mean $\Delta$ lifts (S3 $-$ S0)", fontsize=7.9)
    add_panel_label(ax1, "a", x=-0.25, y=1.08)

    handles = [
        Line2D([0], [0], color=METHOD_STYLE[p][0], lw=LW["data"], ls=METHOD_STYLE[p][2],
               marker=METHOD_STYLE[p][1], markersize=4.4, label=METHOD_STYLE[p][3])
        for p in ["PR", "LEGACY_BEAM", "CSCO", "CSCO++"]
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.60, 0.985), ncol=4, fontsize=7.5, handlelength=2.1, columnspacing=1.0)

    # Panel (b): Seed-level compound interaction I_comp = C_S3 - C_S1 - C_S2 + C_S0 across all 5 policies
    ax2 = fig.add_subplot(gs[1])
    style_axes(ax2, grid_axis="x")
    ax2.axvline(0.0, color=PALETTE["ink"], lw=LW["ref"], ls="--", zorder=2)

    y_labels = []
    all_v = []
    row_means = []
    for idx, pol in enumerate(POLICIES):
        y = len(POLICIES) - 1 - idx
        col, mk, _, disp = METHOD_STYLE[pol]
        vals = []
        for s in [17, 42, 73, 101, 202, 303, 404, 505]:
            if (pol, s) in by_s0 and ("S1_crane48h", pol, s) in by_sc and ("S2_delay5d", pol, s) in by_sc and ("S3_compound", pol, s) in by_sc:
                c0 = by_s0[(pol, s)]["metrics"]["nodes_days"]["N8"]
                c1 = by_sc[("S1_crane48h", pol, s)]["metrics"]["nodes_days"]["N8"]
                c2 = by_sc[("S2_delay5d", pol, s)]["metrics"]["nodes_days"]["N8"]
                c3 = by_sc[("S3_compound", pol, s)]["metrics"]["nodes_days"]["N8"]
                vals.append(c3 - c1 - c2 + c0)
        y_labels.append(f"{disp} (n={len(vals)})")
        if vals:
            all_v.extend(vals)
            m = statistics.mean(vals)
            row_means.append((y, m, col))
            if mk in ("+", "x"):
                ax2.scatter(vals, [y] * len(vals), s=24, marker=mk, color=col, linewidths=0.95, alpha=0.65, zorder=3)
                ax2.scatter([m], [y], s=42, marker="P", facecolor=col, edgecolor=PALETTE["ink"], linewidths=0.65, zorder=5)
            else:
                ax2.scatter(vals, [y] * len(vals), s=18, marker=mk, facecolor="white", edgecolor=col, linewidths=0.85, alpha=0.85, zorder=3)
                ax2.scatter([m], [y], s=36, marker=mk, facecolor=col, edgecolor=PALETTE["ink"], linewidths=0.65, zorder=5)

    # Dedicated clean right-hand column for mean labels (zero overlap with seed markers)
    x_min = min(all_v) - 4.0
    x_data_max = max(all_v)
    x_text = x_data_max + 4.5
    x_right = x_text + 12.5
    ax2.axvline(x_data_max + 2.6, color="#DCE1E6", lw=0.6, ls=":", zorder=1)
    ax2.text(x_text, len(POLICIES) - 0.12, "Mean", fontsize=6.9, color=PALETTE["secondary"], va="bottom", ha="left", fontweight="bold")
    for y, m, _ in row_means:
        txt = f"{m:+.2f} d".replace("-", "\u2212")
        ax2.text(x_text, y, txt, fontsize=7.1, color=PALETTE["ink"], va="center", ha="left")

    ax2.set_yticks(list(range(len(POLICIES))))
    ax2.set_yticklabels(list(reversed(y_labels)), fontsize=7.3)
    ax2.set_xlim(x_min, x_right)
    ax2.set_xticks([-30, -20, -10, 0, 10, 20, 30])
    ax2.set_ylim(-0.65, len(POLICIES) - 0.35)
    ax2.set_xlabel(r"Compound shock interaction $I_{\mathrm{comp}} = C_{S_3} - C_{S_1} - C_{S_2} + C_{S_0}$ (d)", fontsize=7.9, labelpad=2.0)
    add_panel_label(ax2, "b", x=-0.25, y=1.08)

    pdf_p, png_p = save_clean(fig, OUT_DIR, "figS4_disruption_wip", dpi=300)
    print(f"Saved Fig. S4: {pdf_p} and {png_p}")


if __name__ == "__main__":
    build()
