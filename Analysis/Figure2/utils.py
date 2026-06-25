"""utils.py — shared utilities for Figure 2 (FeS cluster parameter analysis).

Provides:
    read_xvg(path)               — parse a GROMACS XVG file into (time_ns, values) arrays.
    load_cys_fe_distances(...)   — read Cys–Fe min-distance XVG files into a DataFrame.
"""

from __future__ import annotations

# ── Self-contained constants (no external project import needed) ──────────────

OKABE_ITO: dict = {
    "black":          "#000000",
    "orange":         "#E69F00",
    "sky":            "#56B4E9",
    "bluish_green":   "#009E73",
    "yellow":         "#F0E442",
    "blue":           "#0072B2",
    "vermillion":     "#D55E00",
    "reddish_purple": "#CC79A7",
}

REPLICATES: list = ["rep1", "rep2", "rep3"]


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


def locate_outputs_root(search_name: str = "fes-cluster-enzymes") -> Path:
    """Walk up the directory tree from this file to find the simulation Outputs dir.

    Searches for <ancestor>/Projects/<search_name>/IspG/WP0_clean/Outputs/.
    Raises FileNotFoundError with a helpful message if not found.
    """
    for p in Path(__file__).parents:
        candidate = p / "Projects" / search_name / "IspG" / "WP0_clean" / "Outputs"
        if candidate.exists():
            return candidate
    raise FileNotFoundError(
        f"Cannot locate Outputs directory via auto-search.\n"
        f"Expected: <PhD root>/Projects/{search_name}/IspG/WP0_clean/Outputs/\n"
        f"Set OUTPUTS_ROOT manually in the notebook constants cell."
    )


from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd


def read_xvg(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Read a GROMACS XVG file.  Returns (time_ns, col1_values).

    Skips comment/directive lines starting with '#' or '@'.
    Time column is converted from ps to ns.
    """
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(("#", "@")):
                continue
            rows.append([float(v) for v in line.split()])
    arr = np.asarray(rows)
    return arr[:, 0] / 1000.0, arr[:, 1]  # ps → ns


def load_cys_fe_distances(
    data_dirs: Dict[str, Path],
    cys_tags: Dict[str, List[str]],
    out_csv: Path,
) -> pd.DataFrame:
    """Read Cys–Fe SG–Fe min-distance XVG files for all states and cysteines.

    Returns a DataFrame with columns: state, cys_tag, time_ns, SG_Fe_dist_A.
    Also writes (or overwrites) *out_csv* for caching.
    """
    records = []
    for state, data_dir in data_dirs.items():
        for cys in cys_tags[state]:
            xvg = data_dir / f"mindist_{cys}_{state}.xvg"
            if not xvg.exists():
                print(f"  Missing: {xvg}")
                continue
            times_ns, dist_nm = read_xvg(xvg)
            dist_A = dist_nm * 10.0
            for t, d in zip(times_ns, dist_A):
                records.append({"state": state, "cys_tag": cys,
                                 "time_ns": t, "SG_Fe_dist_A": d})
    df = pd.DataFrame(records)
    if not df.empty:
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out_csv, index=False)
    return df