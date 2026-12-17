#!/usr/bin/env python3
"""
utils.py — Helper functions for Figure S6 (sampled FldA space: docking vs MD, cluster accessibility).

The panel code itself lives in Analysis/sampled_space/ (compose_figure.py, compose_pooled.py, ...);
this file holds the notebook-level helpers.

Import in the notebook with:
    from utils import *
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

# ── Self-contained constants (no external project import needed) ──────────────

DPI  = 300
EXTS = ("svg", "pdf", "png")


def set_pub_style(
    font_size: float = 8.0,
    line_width: float = 0.8,
    tick_size: float = 3.5,
) -> None:
    """Apply a minimal, publication-ready matplotlib rcParams style."""
    import matplotlib as _mpl
    _mpl.rcParams.update({
        "font.family":        "sans-serif",
        "font.sans-serif":    ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size":          font_size,
        "axes.labelsize":     font_size,
        "axes.titlesize":     font_size,
        "xtick.labelsize":    font_size - 1,
        "ytick.labelsize":    font_size - 1,
        "legend.fontsize":    font_size - 1,
        "axes.linewidth":     line_width,
        "lines.linewidth":    line_width,
        "xtick.major.width":  line_width,
        "ytick.major.width":  line_width,
        "xtick.major.size":   tick_size,
        "ytick.major.size":   tick_size,
        "xtick.direction":    "out",
        "ytick.direction":    "out",
        "axes.spines.top":    False,
        "axes.spines.right":  False,
        "figure.dpi":         300,
        "savefig.dpi":        300,
        "savefig.bbox":       "tight",
        "pdf.fonttype":       42,
        "ps.fonttype":        42,
    })


def nb_show(*args, **kwargs) -> None:
    """Replacement for plt.show in the notebook: display the current figure inline, then close it.

    The sampled_space panel functions call plt.show(); assign ``plt.show = nb_show`` so they render
    inline and do not pile up open figures.
    """
    import matplotlib.pyplot as plt
    from IPython.display import display
    fig = plt.gcf()
    display(fig)
    plt.close(fig)


def save(fig, name: str, out_dir: Path | str = "outputs",
         exts: tuple = EXTS, dpi: int = DPI) -> None:
    """Save a figure in every format in ``exts`` on a white background.

    The bounding box follows rcParams["savefig.bbox"] (``tight`` after set_pub_style), so a
    ``plt.rc_context({"savefig.bbox": "standard"})`` around the call keeps the exact figure size.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in exts:
        fig.savefig(out_dir / f"{name}.{ext}", dpi=dpi, facecolor="white")
    path = (out_dir / name).resolve()
    try:
        path = path.relative_to(Path.cwd().parent)   # e.g. FigureS6/outputs/S6b_distance
    except ValueError:
        pass
    print("wrote", path)


def wmedian(x, w) -> float:
    """Weighted median of x with weights w (first value where the cumulative weight reaches 50 %)."""
    o = np.argsort(x)
    c = np.cumsum(np.asarray(w, dtype=float)[o]) / np.sum(np.asarray(w, dtype=float))
    return np.asarray(x)[o][np.searchsorted(c, 0.5)]
