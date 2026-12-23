"""Shared helpers for the Palomar Now explainer scenes.

Every number drawn on screen comes from video/values.json via V(). A key whose
value is null renders as "NUMBERS PENDING". `used` records lookups (per process;
check_values.py replays draws in-process to collect the full set).
"""
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, FancyArrow, FancyBboxPatch, Rectangle, Wedge  # noqa: E402

VIDEO = Path(__file__).resolve().parents[1]
VALUES = json.loads((VIDEO / "values.json").read_text(encoding="utf-8"))["values"]

W, H, FPS = 1920, 1080, 30
BG = "#0b1026"
FG = "#e8eaf2"
DIM = "#9aa3b8"
BLUE = "#56b4e9"
ORANGE = "#e69f00"
GREEN = "#009e73"
RED = "#d55e00"
YELLOW = "#f0e442"
GREY = "#777777"

used = set()


def V(key):
    """Display string for a values.json key; pending marker if unfilled."""
    used.add(key)
    e = VALUES.get(key)
    if e is None:
        raise KeyError(f"values.json has no key {key!r}")
    return e["value"] if e["value"] is not None else "NUMBERS PENDING"


def pending(key):
    used.add(key)
    e = VALUES.get(key)
    if e is None:
        raise KeyError(f"values.json has no key {key!r}")
    return e["value"] is None


def num(key):
    """Float of a measured value (digits stripped); None if pending."""
    if pending(key):
        return None
    s = "".join(ch for ch in VALUES[key]["value"] if ch.isdigit() or ch in ".-")
    return float(s) if s not in ("", "-", ".") else None


def new_fig():
    fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
    fig.patch.set_facecolor(BG)
    return fig


def full_ax(fig):
    # top band only: the bottom ~14.5% is reserved for burned-in subtitles
    ax = fig.add_axes([0, 0.145, 1, 0.855])
    ax.set_xlim(0, 16)
    ax.set_ylim(0, 9)
    ax.axis("off")
    ax.set_facecolor(BG)
    return ax


def title(ax, text, y=8.35, size=40):
    ax.text(0.6, y, text, color=FG, fontsize=size, fontweight="bold", va="top")


def subtitle(ax, text, y=7.55, size=24, color=DIM):
    ax.text(0.6, y, text, color=color, fontsize=size, va="top", wrap=True)


def footnote(ax, text, y=0.35, size=17):
    ax.text(0.6, y, text, color=DIM, fontsize=size, va="bottom")


def ease(t):
    return t * t * (3 - 2 * t)


def lerp(a, b, t):
    return a + (b - a) * t


def starfield(ax, n=220, seed=7, xlim=(0, 16), ylim=(0, 9)):
    import numpy as np

    rng = np.random.default_rng(seed)
    ax.scatter(
        rng.uniform(*xlim, n), rng.uniform(*ylim, n),
        s=rng.uniform(1, 7, n), c="white", alpha=0.55, linewidths=0, zorder=1,
    )


def card(ax, x, y, w, h, face="#151c38", edge="#3a466e"):
    p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08,rounding_size=0.12",
                       facecolor=face, edgecolor=edge, linewidth=1.4, zorder=2)
    ax.add_patch(p)
    return p


def frame_bytes(fig):
    import io

    buf = io.BytesIO()
    fig.savefig(buf, format="raw", facecolor=fig.get_facecolor())
    return buf.getvalue()
