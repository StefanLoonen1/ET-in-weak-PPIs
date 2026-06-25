"""
utils.py — Figure 1 constants and data loading helpers
=======================================================

Contents
--------
- METHOD_POOL   : maps fine-grained prediction-method labels to display groups
- METHOD_ORDER  : canonical left-to-right order for the RMSD scatter (panel A)
- PLOT_COLORS   : open / closed conformation colours for panel A
- OFFSET        : horizontal jitter offset between open/closed groups (panel A)
- JITTER        : per-point random jitter half-width (panel A)
- TOOL_COLORS   : per-docking-tool colours for panel B (uses OKABE_ITO palette)
- OKABE_ITO     : re-exported from the project's shared constants module
- load_rmsd_data : load or compute Cα RMSD results (with CSV cache)
- load_docking_data : parse multi-source docking CSVs into a merged DataFrame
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


import re
from pathlib import Path
from typing import List, Optional

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Panel 1B — Cα RMSD scatter
# ---------------------------------------------------------------------------

# Map fine-grained method labels produced by rmsd_structure_comparison.py to
# the display groups shown on the x-axis.  Template variants of the same tool
# are pooled into one group.
METHOD_POOL: dict[str, str] = {
    "AlphaFold3":          "AF3",
    "Boltz2_notemplated":  "Boltz2",
    "Boltz2_2y0f":         "Boltz2",
    "Boltz2_4g9p":         "Boltz2",
    "Chai1":               "Chai1",
    "Robetta_notemplated": "Robetta",
    "Robetta_2y0f":        "Robetta",
    "Robetta_4g9p":        "Robetta",
    "Homology_open":       "MODELLER",
    "Homology_closed":     "MODELLER",
}

# Canonical display order for the RMSD scatter x-axis
METHOD_ORDER: list[str] = ["MODELLER", "AF3", "Boltz2", "Chai1", "Robetta"]

# Colours for open (2y0f) and closed (4g9p) conformations
PLOT_COLORS: dict[str, str] = {
    "open":   "#56B4E9",
    "closed": "#E69F00",
}

# Horizontal offset between open and closed point clouds (in x-axis units)
OFFSET: float = 0.25

# Half-width of per-point uniform random jitter (in x-axis units)
JITTER: float = 0.04

# ---------------------------------------------------------------------------
# Panel 1D — Docking filter
# ---------------------------------------------------------------------------

# Per-tool colours drawn from the Okabe-Ito colour-blind-safe palette
TOOL_COLORS: dict[str, str] = {
    "Boltz2":       OKABE_ITO["bluish_green"],
    "Chai1":        OKABE_ITO["reddish_purple"],
    "ZDOCK_open":   OKABE_ITO["sky"],
    "ZDOCK_closed": OKABE_ITO["orange"],
    "HDOCK_open":   OKABE_ITO["vermillion"],
    "HDOCK_closed": OKABE_ITO["blue"],
}


# ---------------------------------------------------------------------------
# Data loading helpers
# ---------------------------------------------------------------------------

def load_rmsd_data(
    structure_root: Path,
    methods: List[str],
    out_dir: Path,
    ref_open: Path,
    ref_closed: Path,
) -> pd.DataFrame:
    """Load Cα RMSD results from cache CSV, or compute and cache them."""
    import importlib
    import sys as _sys

    rmsd_cache = out_dir / "rmsd" / "rmsd_results.csv"
    if rmsd_cache.exists():
        return pd.read_csv(rmsd_cache)

    # Locate the fes-cluster-enzymes project root via locate_outputs_root() and
    # add it to sys.path so the rmsd_structure_comparison module can be imported.
    _fce_root = str(locate_outputs_root().parents[2])
    if _fce_root not in _sys.path:
        _sys.path.insert(0, _fce_root)

    import IspG.WP0_clean.Analysis.scripts.rmsd_structure_comparison as _rsc
    importlib.reload(_rsc)
    return _rsc.run_comparison(
        root=structure_root,
        ref_2y0f=ref_open,
        ref_4g9p=ref_closed,
        outdir=out_dir / "rmsd",
        methods=methods,
    )


def _basename_noext(x: str) -> str:
    s = Path(str(x).strip()).name
    return re.sub(r"\.(pdb|gro|cif|mmcif)$", "", s, flags=re.IGNORECASE)


def _model_key(x) -> str:
    if pd.isna(x):
        return ""
    s = re.sub(r"[^\w]+", "_", _basename_noext(str(x)).lower()).strip("_")
    nums = re.findall(r"\d+", s)
    return f"model_{int(nums[-1])}" if nums else s


def _first_col(df: pd.DataFrame, cols: List[str]) -> Optional[str]:
    return next((c for c in cols if c in df.columns), None)


def load_docking_data(fig1d_src: Path) -> pd.DataFrame:
    """Parse all six docking source CSVs and return a merged DataFrame.

    Returns columns: method, docking_tool, conformation, cofactor_dist_A, haddock3_score
    """
    score_files = {
        "summary_Boltz2.csv":       ("Boltz2", "Boltz2",       None),
        "summary_chai1.csv":        ("Chai1",  "Chai1",        None),
        "summary_ZDOCK_open.csv":   ("ZDOCK",  "ZDOCK_open",   "open"),
        "summary_ZDOCK_closed.csv": ("ZDOCK",  "ZDOCK_closed", "closed"),
        "summary_open_HDOCK.csv":   ("HDOCK",  "HDOCK_open",   "open"),
        "summary_closed_HDOCK.csv": ("HDOCK",  "HDOCK_closed", "closed"),
    }
    dist_files = {
        "fmn_fe4_mindist_Boltz2.csv":       "Boltz2",
        "N5_FE4_mindist_Chai1.csv":         "Chai1",
        "N5_fe4_mindist_ZDOCK_open.csv":    "ZDOCK_open",
        "N5_fe4_mindist_ZDOCK_closed.csv":  "ZDOCK_closed",
        "fmn_fe4_mindist_HDOCK_open.csv":   "HDOCK_open",
        "fmn_fe4_mindist_HDOCK_closed.csv": "HDOCK_closed",
    }
    dcol = "min_dist_FMN_fe4_Angstrom"

    score_frames = []
    for fname, (method, tool, conf) in score_files.items():
        df = pd.read_csv(fig1d_src / fname)
        sum_col = _first_col(df, ["interface_sum_ispg_flda", "interface_sum_AC_BC"])
        if sum_col:
            df["haddock3_score"] = pd.to_numeric(df[sum_col], errors="coerce")
        elif "interface_A_G_score" in df.columns:
            df["haddock3_score"] = (
                pd.to_numeric(df["interface_A_G_score"], errors="coerce")
                + pd.to_numeric(df["interface_B_G_score"], errors="coerce")
            )
        else:
            df["haddock3_score"] = (
                pd.to_numeric(df["interface_A_C_score"], errors="coerce")
                + pd.to_numeric(df["interface_B_C_score"], errors="coerce")
            )
        mcol = _first_col(df, ["input_pdb", "rewritten_pdb", "scored_pdb", "model"])
        df["model_key"] = df[mcol].map(_model_key)
        df["method"], df["docking_tool"], df["conformation"] = method, tool, conf
        score_frames.append(
            df[["method", "docking_tool", "conformation", "model_key", "haddock3_score"]]
        )

    dist_frames = []
    for fname, tool in dist_files.items():
        df = pd.read_csv(fig1d_src / fname)
        if dcol not in df.columns:
            alt = _first_col(df, ["min_distance", "min_dist", "mindist", "distance"])
            df = df.rename(columns={alt: dcol})
        df["model_key"] = df["model"].map(_model_key)
        df["docking_tool"] = tool
        dist_frames.append(df[["docking_tool", "model_key", dcol]])

    scores = pd.concat(score_frames, ignore_index=True)
    dists  = pd.concat(dist_frames,  ignore_index=True)
    return scores.merge(
        dists.rename(columns={dcol: "cofactor_dist_A"}),
        on=["docking_tool", "model_key"],
        how="left",
    )