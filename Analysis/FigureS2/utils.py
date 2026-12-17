#!/usr/bin/env python3
"""
utils.py — Helper functions for Figure S2 (AI-predictor confidence, pLDDT).

Import in the notebook with:
    from utils import *
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

# ── Self-contained constants (no external project import needed) ──────────────

# House style (as Figure3/utils.base_axes): y-grid only, dark left/bottom spines
GRID_COLOR  = "#D9D9CC"
SPINE_COLOR = "#222222"

# Black-edged markers as in Fig. 3C (Figure3/utils: MARKER_OUTER_DIAM x MARKER_SCALE, MARKER_MEW)
MARKER_OUTER_DIAM = float(np.sqrt(44.0))   # ≈ 6.63 pt base outer diameter
MARKER_SCALE      = 1.2
MARKER_MEW        = 1.2
MARKER_S          = (MARKER_OUTER_DIAM * MARKER_SCALE) ** 2   # scatter size (pt²)

MM = 1 / 25.4                              # millimetres → inches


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


def style_axes(ax) -> None:
    """y-grid only, dark left/bottom spines, no top/right ticks."""
    ax.grid(axis="y", linewidth=0.75, alpha=0.55, color=GRID_COLOR)
    ax.set_axisbelow(True)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(SPINE_COLOR)
    ax.tick_params(top=False, right=False)


def save(fig, name: str, out_dir: Path | str = "outputs") -> None:
    """Save a figure as PNG, PDF and SVG (300 dpi, tight bbox)."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(out_dir / f"{name}.{ext}", dpi=300, bbox_inches="tight")


def cif_ca_bfactors(path) -> list[tuple[int, float]]:
    """(residue number, B-factor) for every protein CA in an mmCIF file (AF3 / Chai-1 store pLDDT there)."""
    cols, out, in_loop = [], [], False
    with open(path) as fh:
        for line in fh:
            if line.startswith("_atom_site."):
                cols.append(line.split(".", 1)[1].strip()); in_loop = True; continue
            if in_loop and line.startswith(("ATOM", "HETATM")):
                d = dict(zip(cols, line.split()))
                if d["group_PDB"] == "ATOM" and d["label_atom_id"] == "CA":
                    out.append((int(d.get("auth_seq_id", d["label_seq_id"])), float(d["B_iso_or_equiv"])))
            elif in_loop and out and line.startswith("#"):
                break
    return out
