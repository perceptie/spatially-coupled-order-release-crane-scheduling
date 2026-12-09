"""Build Fig. 7 : Full-Horizon Disruption Propagation and Recovery Dynamics.

Exact IJPR interact.cls width: 143.40 mm x 94.00 mm (5.6455 in x 3.7008 in).
Reads ONLY freshly audited Panel C (S1 Crane-2 48h breakdown, S2 5d material arrival delay)
paired strictly against each policy's own matched zero-stress Panel A (S0) trajectory.
Right-continuous step curves ONLY (no smoothing or artificial interpolation).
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
POLICIES = ["PR", "LEGACY_BEAM", "CSCO", "CSCO++"]


def step_eval(curve: list[list[float]], t_val: float) -> float:
    """Right-continuous step evaluation of cumulative completed lifts at day t_val."""
    if not curve:
        return 0.0
    ts = [p[0] for p in curve]
    idx = bisect.bisect_right(ts, t_val) - 1
    if idx < 0:
        return 0.0
    return float(curve[idx][1])


def scatter_peak(ax, x_val: float, y_val: float, mk: str, col: str) -> None:
    """Plot peak-deficit marker cleanly without matplotlib unfilled-marker warnings."""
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

    # Common event-time tau = t - 210.0 d grid (exact 0.25d near onset, 1.0d tail through full PR completion; step='post')
    taus = sorted(set(
        [round(-5.0 + 0.5 * k, 2) for k in range(0, 11)]
        + [round(0.25 * k, 2) for k in range(0, 281)]
        + [round(70.0 + 1.0 * k, 2) for k in range(1, 250)]
    ))

    fig = plt.figure(figsize=(WIDTH_IN, 94.0 * MM_TO_IN))
    outer = gridspec.GridSpec(
        2, 1, figure=fig,
        height_ratios=[1, 1],
        left=0.145, right=0.978, top=0.895, bottom=0.095, hspace=0.36,
    )

    scenarios = [
        ("a", "S1_crane48h", r"Scenario S1: Unplanned 48 h Crane-2 breakdown (blind onset at $\tau = 0$)", (0.0, 2.0), "Actual 48 h outage envelope", (-54, 56), [-40, -20, 0, 20, 40]),
        ("b", "S2_delay5d",  r"Scenario S2: Unplanned 5-day Cfg. 4–5 arrival delay (blind onset at $\tau = 0$)", (0.0, 5.0), "5-day arrival-floor delay window", (-66, 36), [-60, -40, -20, 0, 20]),
    ]

    for row_idx, (letter, scen, title, nom_win, win_label, ylims, yticks) in enumerate(scenarios):
        sub = outer[row_idx].subgridspec(2, 1, height_ratios=[28, 8], hspace=0.07)
        ax = fig.add_subplot(sub[0])
        ax_r = fig.add_subplot(sub[1], sharex=ax)
        style_axes(ax, grid_axis="y")
        ax.axhline(0.0, color=PALETTE["ink"], lw=LW["ref"], ls="-", zorder=2)
        ax.axvline(0.0, color=PALETTE["shock"], lw=0.85, ls="--", zorder=3)
        ax_r.axvline(0.0, color=PALETTE["shock"], lw=0.85, ls="--", zorder=3)

        act_starts, act_ends = [], []
        policy_intervals: dict[str, list[tuple[float, float]]] = {p: [] for p in POLICIES}
        policy_ends_all8: dict[str, list[float]] = {p: [] for p in POLICIES}

        for pol in POLICIES:
            col, mk, ls, disp = METHOD_STYLE[pol]
            all8_seeds = [s for (sc, p, s) in by_sc if sc == scen and p == pol]
            for s in all8_seeds:
                policy_ends_all8[pol].append(by_sc[(scen, pol, s)]["metrics"]["nodes_days"]["N8"] - ONSET_DAY)
                da = by_sc[(scen, pol, s)]["metrics"].get("disruption_audit", {})
                if scen == "S1_crane48h":
                    for _, ivs in (da.get("materialized_outages_us") or {}).items():
                        for a_us, b_us in ivs:
                            a_tau = a_us / 86400e6 - ONSET_DAY
                            b_tau = b_us / 86400e6 - ONSET_DAY
                            act_starts.append(a_tau)
                            act_ends.append(b_tau)
                            policy_intervals[pol].append((a_tau, b_tau))
                else:
                    rev_us = da.get("revealed_at_us")
                    if rev_us is not None:
                        a_tau = rev_us / 86400e6 - ONSET_DAY
                        b_tau = 5.0
                        act_starts.append(a_tau)
                        act_ends.append(b_tau)
                        policy_intervals[pol].append((a_tau, b_tau))

            paired_seeds = [s for s in all8_seeds if (pol, s) in by_s0]
            if not paired_seeds:
                continue
            max_d_pol = max(
                max(by_s0[(pol, s)]["metrics"]["nodes_days"]["N8"], by_sc[(scen, pol, s)]["metrics"]["nodes_days"]["N8"])
                for s in paired_seeds
            )
            valid_taus = [t for t in taus if t <= (max_d_pol - ONSET_DAY) + 2.0]
            mean_diff = []
            for tau in valid_taus:
                t_abs = ONSET_DAY + tau
                diffs = [
                    step_eval(by_sc[(scen, pol, s)]["metrics"]["lift_progress_curve"], t_abs)
                    - step_eval(by_s0[(pol, s)]["metrics"]["lift_progress_curve"], t_abs)
                    for s in paired_seeds
                ]
                mean_diff.append(statistics.mean(diffs))

            ax.step(valid_taus, mean_diff, where="post", color=col, lw=LW["data"], ls=ls, zorder=4)
            if mean_diff:
                i_min = min(range(len(mean_diff)), key=lambda i: mean_diff[i])
                scatter_peak(ax, valid_taus[i_min], mean_diff[i_min], mk, col)

        # Shade actual interval envelope in main axis
        env_a = min(act_starts) if act_starts else nom_win[0]
        env_b = max(act_ends) if act_ends else nom_win[1]
        ax.axvspan(env_a, env_b, color=PALETTE["shock_fill"], alpha=0.75, zorder=1)
        ax.text(env_b + 3.0, 0.94, win_label, transform=ax.get_xaxis_transform(),
                fontsize=7.0, color=PALETTE["shock"], va="top", ha="left", style="italic")

        # Embedded event rail: actual shock reveal/outage (left) + post-shock terminal N8 span & mean (right, all n=8)
        for p_idx, pol in enumerate(POLICIES):
            y_r = len(POLICIES) - 1 - p_idx
            col, mk, _, _ = METHOD_STYLE[pol]
            ivs = policy_intervals[pol]
            if ivs:
                ax_r.hlines(y_r, min(x[0] for x in ivs), max(x[1] for x in ivs), color=PALETTE["shock"], lw=1.6, zorder=3)
                ax_r.scatter([min(x[0] for x in ivs)], [y_r], s=7, color=col, zorder=4)
            ends = policy_ends_all8[pol]
            if ends:
                ax_r.hlines(y_r, min(ends), max(ends), color=col, lw=1.25, alpha=0.85, zorder=3)
                m_end = statistics.mean(ends)
                if mk in ("+", "x"):
                    ax_r.scatter([m_end], [y_r], s=22, marker=mk, color=col, linewidths=1.1, zorder=5)
                else:
                    ax_r.scatter([m_end], [y_r], s=14, marker=mk, facecolor=col, edgecolor=PALETTE["ink"], linewidths=0.35, zorder=5)

        if row_idx == 0:
            ax_r.text(105.0, 1.5, "Shock window (left) & post-shock N8 range/mean, n=8 (right)",
                      fontsize=6.4, color=PALETTE["secondary"], va="center", ha="center", style="italic")

        ax_r.set_yticks(list(range(len(POLICIES))))
        ax_r.set_yticklabels(["" for _ in POLICIES])
        ax_r.set_ylim(-0.65, len(POLICIES) - 0.35)
        ax_r.set_ylabel("Event\nrail", fontsize=6.8, color=PALETTE["secondary"], rotation=0, labelpad=14, va="center")
        for sp in ("top", "right", "left"):
            ax_r.spines[sp].set_visible(False)
        ax_r.tick_params(axis="y", length=0)
        ax_r.spines["bottom"].set_color(PALETTE["ink"])
        ax_r.spines["bottom"].set_linewidth(LW["axis"])

        ax.set_xlim(-6.0, 296.0)
        ax.set_ylim(*ylims)
        ax.set_yticks(yticks)
        ax.tick_params(axis="x", labelbottom=False)
        ax.set_ylabel(r"Mean $\Delta$ lifts", fontsize=7.9)
        ax.set_title(title, fontsize=7.8, loc="left", pad=2.5, color=PALETTE["ink"])
        add_panel_label(ax, letter, x=-0.16, y=1.08)

        if row_idx == 1:
            ax_r.set_xlabel(r"Event time relative to exogenous shock onset, $\tau = t - T_{\mathrm{shock}}$ (d)", fontsize=8.0, labelpad=2.0)
        else:
            ax_r.tick_params(axis="x", labelbottom=False)

    handles = [
        Line2D([0], [0], color=METHOD_STYLE[p][0], lw=LW["data"], ls=METHOD_STYLE[p][2],
               marker=METHOD_STYLE[p][1], markersize=4.4, label=METHOD_STYLE[p][3])
        for p in POLICIES
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.56, 0.985), ncol=4, fontsize=7.6, handlelength=2.2, columnspacing=1.1)

    pdf_p, png_p = save_clean(fig, OUT_DIR, "fig07_disruption_recovery", dpi=300)
    print(f"Saved Fig. 7: {pdf_p} and {png_p}")


if __name__ == "__main__":
    build()
