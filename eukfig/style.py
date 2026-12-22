"""Shared plot style: colours, fonts, and one save function used by every panel.

Colours come from the validated reference palette (categorical slots, fixed order).
Every palette that is drawn with touching marks is listed in PALETTES_TO_CHECK and can be
re-validated with `python -m eukfig.palette_check --repo` after any change.

`save_panel` writes <name>.pdf (editable text), <name>.svg, <name>.png
(300 dpi), the plotted numbers as <name>.tsv, and one row per panel in PROVENANCE.tsv.
"""
from __future__ import annotations

import datetime as _dt
import os
import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

# ---- ink and surfaces ---------------------------------------------------------------
SURFACE = "#ffffff"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
BASELINE = "#c3c2b7"

# ---- categorical slots (reference palette, light mode) ------------------------------
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
MAGENTA, GREEN, VIOLET, RED = "#e87ba4", "#008300", "#4a3aa7", "#e34948"
CATEGORICAL = [BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED]

# sequential (one hue, light -> dark) for heatmaps
BLUE_RAMP = ["#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7", "#3987e5",
             "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#104281", "#0d366b"]

# ---- semantic assignments ----------------------------------------------------------
# evolutionary events on a branch (same meaning as the iHam/pyham phylostratigraphy;
# gained is aqua instead of green because green next to orange fails CVD separation)
EVENTS = {"gained": AQUA, "duplicated": ORANGE, "retained": BLUE, "lost": RED}
# stack order as drawn (lost below the axis, then upwards)
EVENTS_STACK = ["lost", "retained", "duplicated", "gained"]

# OMA database vs EukaryOMA (Fig 2)
OMA = BLUE
EUKARYOMA = GREEN

# Fig 1: proteome sources (slot order) and shared taxa
SOURCE_COLORS = CATEGORICAL[:7]
SHARED_TAXA = {"Reference proteomes": BLUE, "Overlap": VIOLET, "Other sources": YELLOW}

# EukaryOMA brand colour used for tree accents in Fig 1 (the draft figure's teal)
ACCENT = "#3a8f8f"

# OMArk's own colour convention (kept so the panel reads like any OMArk plot)
OMARK = {
    "Single": "#46bea1", "Duplicated": "#cfee8e", "Missing": "#ed1c5a",
    "Consistent": "#3db7e9", "Contamination": "#e69f00", "Inconsistent": "#8a5df1", "Unknown": "#000000",
}

PALETTES_TO_CHECK = [
    ("events (stack order)", [EVENTS[k] for k in EVENTS_STACK], "adjacent"),
    ("OMA vs EukaryOMA", [OMA, EUKARYOMA], "adjacent"),
    ("proteome sources", SOURCE_COLORS, "adjacent"),
    ("shared taxa", list(SHARED_TAXA.values()), "adjacent"),
]

# ---- matplotlib defaults ----------------------------------------------------------
MM = 1 / 25.4  # inches per mm; journals give widths in mm (single column ~ 85, double ~ 180)


def apply_style(base_size: float = 7.0) -> None:
    import logging
    logging.getLogger("fontTools").setLevel(logging.ERROR)  # PDF font subsetting chatter
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": base_size,
        "axes.titlesize": base_size + 1,
        "axes.labelsize": base_size,
        "xtick.labelsize": base_size - 0.5,
        "ytick.labelsize": base_size - 0.5,
        "legend.fontsize": base_size - 0.5,
        "legend.title_fontsize": base_size,
        "axes.edgecolor": BASELINE,
        "axes.labelcolor": INK,
        "axes.titlecolor": INK,
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "grid.color": GRID,
        "grid.linewidth": 0.5,
        "xtick.color": INK_2,
        "ytick.color": INK_2,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "legend.frameon": False,
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.03,
        "pdf.fonttype": 42,   # editable text in vector editors
        "svg.fonttype": "none",
        "lines.linewidth": 1.5,
        "patch.linewidth": 0,
    })


def ygrid(ax) -> None:
    """Recessive horizontal hairlines behind the data."""
    ax.yaxis.grid(True, color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)


def xgrid(ax) -> None:
    ax.xaxis.grid(True, color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)


def thousands(x, _pos=None) -> str:
    return f"{x:,.0f}"


# ---- saving -------------------------------------------------------------------------
def _git_commit(repo: Path) -> str:
    try:
        out = subprocess.run(["git", "-C", str(repo), "describe", "--always", "--dirty"],
                             capture_output=True, text=True, timeout=10)
        return out.stdout.strip() or "no-git"
    except Exception:
        return "no-git"


def save_panel(fig, outdir, name: str, table: pd.DataFrame | None = None, *, dataset: str = "",
               inputs=(), note: str = "", formats=("pdf", "svg", "png"), dpi: int = 300) -> Path:
    """Save one panel in every format, its data table, and a provenance row."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        fig.savefig(outdir / f"{name}.{fmt}", dpi=dpi)
    plt.close(fig)
    if table is not None:
        table.to_csv(outdir / f"{name}.tsv", sep="\t", index=False)
    repo = Path(__file__).resolve().parents[1]
    prov = outdir / "PROVENANCE.tsv"
    # a release build sets SOURCE_DATE_EPOCH (also read by matplotlib for the PDF dates) and
    # EUKFIG_RELEASE, so that the panels and this table do not change from one identical build to the next
    epoch = os.environ.get("SOURCE_DATE_EPOCH")
    when = _dt.datetime.utcfromtimestamp(int(epoch)) if epoch else _dt.datetime.now()
    row = {
        "panel": name,
        "written": when.strftime("%Y-%m-%d %H:%M"),
        "dataset": dataset,
        "inputs": ";".join(os.path.relpath(p, repo) if str(p).startswith(str(repo)) else str(p) for p in inputs),
        "repo_commit": os.environ.get("EUKFIG_RELEASE") or _git_commit(repo),
        "note": note,
    }
    old = pd.read_csv(prov, sep="\t", dtype=str) if prov.exists() else pd.DataFrame(columns=list(row))
    old = old[old["panel"] != name]
    pd.concat([old, pd.DataFrame([row])], ignore_index=True).sort_values("panel").to_csv(prov, sep="\t", index=False)
    return outdir / f"{name}.pdf"


def panel_letter(ax, letter: str, dx: float = -0.12, dy: float = 1.04) -> None:
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left", color=INK)
