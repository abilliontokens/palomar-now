"""Shared plotting style and paths for the paper figures.

Every figure script in this folder imports this module, reads only committed
files from ``results/``, and writes ``<name>.pdf`` and ``<name>.png`` next to
itself.  Run any script with the project venv from the repo root, for example
``.venv/Scripts/python.exe paper/figures/fig_cutflow.py``, or run all of them
with ``.venv/Scripts/python.exe paper/figures/make_all.py``.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

FIG_DIR = Path(__file__).resolve().parent
ROOT = FIG_DIR.parents[1]
RESULTS = ROOT / "results"

# Colour-blind-safe palette (Okabe-Ito).
C_BLUE = "#0072B2"
C_ORANGE = "#E69F00"
C_GREEN = "#009E73"
C_RED = "#D55E00"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_GREY = "#777777"
C_YELLOW = "#F0E442"

plt.rcParams.update(
    {
        "font.size": 8,
        "axes.titlesize": 8.5,
        "axes.labelsize": 8,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "lines.linewidth": 1.2,
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
    }
)


def save(fig, name):
    """Write ``name``.pdf and ``name``.png into the figures folder."""
    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)
    print("wrote", FIG_DIR / f"{name}.pdf")
