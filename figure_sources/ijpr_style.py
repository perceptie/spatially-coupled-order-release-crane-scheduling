"""Unified IJPR Visual Grammar for CYRCS V3 Flagship Submission.

Single authoritative source of dimensions, typography, colors, markers, and
metadata-clean export helpers shared across ALL Matplotlib figures and native
PPTX scripts (Figs. 1–9 and Figs. S1–S4).

Target template: Taylor & Francis interact.cls v1.03 (34pc = 408 TeX pt =
143.3956 mm = 5.6455 in textwidth).
"""
from __future__ import annotations

from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt

# Exact interact.cls textwidth
WIDTH_MM = 143.40
WIDTH_IN = 143.3956 / 25.4  # 5.6455 in
MM_TO_IN = 1.0 / 25.4

# Unified color identity (locked across Blender annotations, PPTX, Matplotlib)
PALETTE = {
    "ink": "#202C37",
    "secondary": "#5D6873",
    "grid": "#DCE1E5",
    "bg_light": "#F6F8FA",
    "white": "#FFFFFF",
    # Method & structural role colors
    "csco": "#00476F",          # navy: rail / nominal CSCO
    "csco_fill": "#E8F1F6",
    "csco_plus": "#007F6E",     # teal: yard / admission / CSCO+
    "csco_plus_fill": "#E6F4F1",
    "csco_pp": "#D0805B",       # terracotta: overdue promotion / CSCO++ / interaction
    "csco_pp_fill": "#FAEDE6",
    "pgb_pp": "#9C5638",        # deep terracotta: Mode 3 no-LNS ablation CSCO_PGB++
    "pgb_plus": "#00594D",      # deep teal: Mode 1 no-LNS ablation CSCO_PGB+
    "bound": "#855584",         # purple: certified lower bound / exact certificate
    "bound_fill": "#F3ECF3",
    "shock": "#A57400",         # ochre: disruption interval / release semantics / yield arrow
    "shock_fill": "#FBF3DE",
    "baseline": "#A1A7AD",      # gray: PR / LEGACY_BEAM / LEGACY_FULL
    "baseline_dark": "#6E767E",
    "baseline_fill": "#F1F3F5",
    "cap50": "#4E6E81",         # slate blue-gray: CONWIP area-cap baseline
}

# Method visual grammar: (color, marker, linestyle, display_label)
METHOD_STYLE = {
    "PR":           (PALETTE["baseline_dark"], "+", (0, (5, 2)), "PR"),
    "LEGACY_BEAM":  (PALETTE["baseline"],      "v", ":",          "Legacy beam"),
    "LEGACY_FULL":  (PALETTE["baseline_dark"], "x", "-.",         "Legacy full"),
    "CSCO":         (PALETTE["csco"],          "o", "--",         "CSCO"),
    "CSCO_CAP50":   (PALETTE["cap50"],         "P", (0, (3, 1, 1, 1)), "CSCO_CAP50"),
    "CSCO_PGB+":    (PALETTE["pgb_plus"],      "^", "-.",         "CSCO_PGB+"),
    "CSCO_PGB++":   (PALETTE["pgb_pp"],        "^", "-.",         "CSCO_PGB++"),
    "CSCO+":        (PALETTE["csco_plus"],     "s", "-",          "CSCO+"),
    "CSCO++":       (PALETTE["csco_pp"],       "D", "-",          "CSCO++"),
}

# Fleet size K shapes (strictly for transfer trade-off panel, separate from policy legend)
K_MARKER = {3: "o", 4: "s", 5: "^", 6: "D"}

# Font hierarchy (pt) — core information >= 7.5 pt
FONT = {
    "panel": 9.5,
    "title": 8.5,
    "axis_label": 8.5,
    "tick": 8.0,
    "legend": 8.0,
    "annot": 7.8,
}

# Linewidth hierarchy (pt)
LW = {
    "data": 1.25,
    "data_thin": 0.9,
    "axis": 0.65,
    "grid": 0.40,
    "ref": 0.70,
    "arrow": 0.85,
}


def hex_to_rgb(hex_color: str) -> tuple[int, int, int]:
    h = hex_color.lstrip("#")
    return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)


def apply_mpl_style() -> None:
    """Configure Matplotlib globally to match IJPR unified typography and lines."""
    mpl.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "Nimbus Roman", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": FONT["axis_label"],
        "axes.titlesize": FONT["title"],
        "axes.labelsize": FONT["axis_label"],
        "xtick.labelsize": FONT["tick"],
        "ytick.labelsize": FONT["tick"],
        "legend.fontsize": FONT["legend"],
        "axes.edgecolor": PALETTE["ink"],
        "axes.labelcolor": PALETTE["ink"],
        "axes.linewidth": LW["axis"],
        "xtick.color": PALETTE["ink"],
        "ytick.color": PALETTE["ink"],
        "xtick.major.width": LW["axis"],
        "ytick.major.width": LW["axis"],
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "grid.color": PALETTE["grid"],
        "grid.linewidth": LW["grid"],
        "grid.linestyle": "-",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": PALETTE["ink"],
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "pdf.fonttype": 42,   # TrueType embedded (zero Type 3)
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "legend.frameon": False,
    })


def strip_pdf_metadata(pdf_path: Path) -> None:
    """Completely purge PDF /Info, XMP catalog /Metadata, and outline bookmarks."""
    import pymupdf
    doc = pymupdf.open(str(pdf_path))
    doc.set_metadata({})
    doc.del_xml_metadata()
    doc.set_toc([])
    tmp = pdf_path.with_suffix(".clean.pdf")
    doc.save(str(tmp), garbage=4, deflate=True, clean=True)
    doc.close()
    tmp.replace(pdf_path)


def save_clean(fig: plt.Figure, out_dir: Path, stem: str, dpi: int = 300) -> tuple[Path, Path]:
    """Export clean metadata-free vector PDF and 300-dpi PNG."""
    out_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = out_dir / f"{stem}.pdf"
    png_path = out_dir / f"{stem}.png"
    empty_meta = {
        "Title": "", "Author": "", "Subject": "", "Keywords": "",
        "Creator": "", "Producer": "", "CreationDate": None,
    }
    fig.savefig(pdf_path, format="pdf", metadata=empty_meta)
    fig.savefig(png_path, format="png", dpi=dpi, metadata={"Title": "", "Author": "", "Software": ""})
    plt.close(fig)
    strip_pdf_metadata(pdf_path)
    return pdf_path, png_path


def style_axes(ax: plt.Axes, grid_axis: str = "x") -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(PALETTE["ink"])
    ax.spines["bottom"].set_color(PALETTE["ink"])
    ax.spines["left"].set_linewidth(LW["axis"])
    ax.spines["bottom"].set_linewidth(LW["axis"])
    if grid_axis:
        ax.grid(True, axis=grid_axis, color=PALETTE["grid"], linewidth=LW["grid"], zorder=0)
    ax.set_axisbelow(True)


def add_panel_label(ax: plt.Axes, letter: str, x: float = -0.10, y: float = 1.06) -> None:
    ax.text(
        x, y, f"({letter})",
        transform=ax.transAxes,
        fontsize=FONT["panel"],
        fontweight="bold",
        color=PALETTE["ink"],
        va="bottom",
        ha="left",
    )
