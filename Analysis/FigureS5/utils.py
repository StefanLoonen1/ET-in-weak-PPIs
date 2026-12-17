#!/usr/bin/env python3
"""
utils.py — Standalone helper functions for Figure S5 (nsq_open).

Copied from FigureS3/utils.py; no sys.path injection required.

Import in the notebook with:
    from utils import *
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


def locate_outputs_root() -> Path:
    """Return the Outputs/ directory of this repository (ET in weak PPIs).

    Resolved relative to this file: <repo_root>/Outputs.
    """
    outputs = Path(__file__).resolve().parents[2] / "Outputs"
    if not outputs.exists():
        raise FileNotFoundError(
            f"Cannot locate Outputs directory.\n"
            f"Expected: {outputs}\n"
            f"Set OUTPUTS_ROOT manually in the notebook constants cell."
        )
    return outputs


import math
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.offsetbox import DrawingArea, AnnotationBbox
from matplotlib.ticker import LogFormatterMathtext, LogLocator, NullFormatter

# Make the project root importable (3 levels up from Figure3/)


# ── Residue numbering constants ───────────────────────────────────────────────
ISP_A_START, ISP_A_END = 1, 372
FLD_START,   FLD_END   = 374, 549
ISP_B_START, ISP_B_END = 550, 921

# ── XVG reader ────────────────────────────────────────────────────────────────

def read_xvg(path: Path) -> pd.DataFrame:
    """
    Read a GROMACS .xvg file, skipping # and @ header/annotation lines.
    Returns a DataFrame with columns x, y (and y1, y2, ... if multi-column).
    """
    rows: List[List[float]] = []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("#", "@")):
                continue
            parts = line.split()
            if len(parts) >= 2:
                try:
                    rows.append([float(p) for p in parts])
                except ValueError:
                    pass
    if not rows:
        return pd.DataFrame(columns=["x", "y"])
    arr = np.array(rows)
    if arr.shape[1] == 2:
        cols = ["x", "y"]
    else:
        cols = ["x", "y"] + [f"y{i}" for i in range(2, arr.shape[1])]
    return pd.DataFrame(arr, columns=cols)


# ── RMSF stitching (A → C → B) ───────────────────────────────────────────────

RMSF_GAP           = 30
RMSF_CHAIN_ORDER   = ("A", "C", "B")
RMSF_CHAIN_LENGTHS = {"A": 372, "C": 372, "B": 176}


def rmsf_stitch(df: pd.DataFrame) -> pd.DataFrame:
    """
    Split raw RMSF data into three chain segments (detected by x-resets) and
    stitch them in A→C→B order with RMSF_GAP spacing.

    Input: DataFrame with columns x (residue index), y (RMSF nm).
    Output: same DataFrame plus x_chain (1-based within chain) and x_plot
            (continuous stitched position) and chain ('A'/'C'/'B').
    """
    x = df["x"].to_numpy()
    starts = [0]
    for i in range(1, len(x)):
        if x[i] < x[i - 1]:
            starts.append(i)
    ends = starts[1:] + [len(df)]
    segs_raw = [df.iloc[s:e].copy() for s, e in zip(starts, ends)]

    # File order: segment 0 = IspG chain A, 1 = FldA (chain C), 2 = IspG chain B
    chain_labels = list(RMSF_CHAIN_ORDER)
    segs: Dict[str, pd.DataFrame] = {}
    for i, ch in enumerate(chain_labels):
        if i >= len(segs_raw):
            break
        s = segs_raw[i].copy()
        xmin = float(s["x"].iloc[0])
        s["x_chain"] = s["x"] - xmin + 1.0
        s["chain"] = ch
        segs[ch] = s

    parts: List[pd.DataFrame] = []
    offset = 0.0
    for i, ch in enumerate(RMSF_CHAIN_ORDER):
        if ch not in segs:
            continue
        seg = segs[ch].copy()
        seg["x_plot"] = seg["x_chain"] + offset
        parts.append(seg)
        offset = float(seg["x_plot"].max())
        if i < len(RMSF_CHAIN_ORDER) - 1:
            offset += float(RMSF_GAP)
    return pd.concat(parts, ignore_index=True) if parts else df.copy()


def apply_rmsf_ticks(ax: plt.Axes) -> None:
    """Set x-ticks for a stitched A→C→B RMSF plot."""
    ticks: List[float] = []
    labels: List[str] = []
    offset = 0.0
    for i, ch in enumerate(RMSF_CHAIN_ORDER):
        L = float(RMSF_CHAIN_LENGTHS[ch])
        ticks += [offset + 1.0, offset + L]
        labels += ["1", str(int(L))]
        offset += L
        if i < len(RMSF_CHAIN_ORDER) - 1:
            offset += float(RMSF_GAP)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels)


def draw_rmsf_gap_lines(ax: plt.Axes) -> None:
    """Draw dotted vertical dividers at chain boundaries."""
    offset = 0.0
    for i, ch in enumerate(RMSF_CHAIN_ORDER):
        offset += float(RMSF_CHAIN_LENGTHS[ch])
        if i < len(RMSF_CHAIN_ORDER) - 1:
            ax.axvline(offset + RMSF_GAP / 2.0,
                       linestyle=":", linewidth=0.8, alpha=0.5, color="black")
            offset += float(RMSF_GAP)


# ── Contact timeseries ────────────────────────────────────────────────────────

def read_contacts_ts(path: Path) -> pd.DataFrame:
    """Read a tab-header / whitespace-data interface contacts timeseries TSV."""
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                cols = line.lstrip("#").strip().split("\t")
                break
    return pd.read_csv(path, sep=r"\s+", comment="#", header=None,
                       names=cols, engine="python")


def read_chain_ts(path: Path) -> pd.DataFrame:
    """Same format as read_contacts_ts — for per-chain saltbridge timeseries."""
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                cols = line.lstrip("#").strip().split("\t")
                break
    return pd.read_csv(path, sep=r"\s+", comment="#", header=None,
                       names=cols, engine="python")


def _occ_columns(df: pd.DataFrame, cond_state: str) -> List[str]:
    pat = re.compile(rf"^{re.escape(cond_state)}_rep[0-9]+_occ$")
    return [c for c in df.columns if pat.match(c)]


def mean_occ(df: pd.DataFrame, cond_state: str) -> pd.Series:
    cols = _occ_columns(df, cond_state)
    if not cols:
        if f"{cond_state}_occ" in df.columns:
            return df[f"{cond_state}_occ"]
        raise KeyError(f"No occupancy columns found for {cond_state!r}")
    return df[cols].mean(axis=1)


# ── Statistics (PMF / ZINB) ───────────────────────────────────────────────────

def empirical_pmf(x: np.ndarray, xs: np.ndarray) -> np.ndarray:
    if x.size == 0:
        return np.zeros_like(xs, dtype=float)
    counts = np.bincount(x.astype(int), minlength=int(xs.max()) + 1)
    pmf = counts.astype(float) / float(x.size)
    return pmf[xs]


def mean_empirical_pmf(rep_series: Dict, reps: Sequence,
                       xs: np.ndarray) -> np.ndarray:
    pmfs = [empirical_pmf(rep_series[rep], xs)
            for rep in reps if rep in rep_series and rep_series[rep].size > 0]
    return (np.mean(np.vstack(pmfs), axis=0) if pmfs
            else np.zeros_like(xs, dtype=float))


def pool_concat(rep_series: Dict, reps: Sequence) -> np.ndarray:
    arrs = [rep_series[rep]
            for rep in reps if rep in rep_series and rep_series[rep].size > 0]
    return np.concatenate(arrs) if arrs else np.array([], dtype=int)


def fit_zinb_moment(x: np.ndarray) -> Tuple[float, float, float]:
    x = x.astype(float)
    if x.size == 0:
        return 0.0, 1e-12, 1.0
    p0 = float(np.mean(x == 0))
    x_pos = x[x > 0]
    if x_pos.size < 5:
        mu = float(np.mean(x_pos)) if x_pos.size > 0 else 1e-12
        return p0, max(mu, 1e-12), 1e9
    mu  = float(np.mean(x_pos))
    var = max(float(np.var(x_pos, ddof=0)), mu + 1e-9)
    k   = max((mu * mu) / max(var - mu, 1e-12), 1e-6)
    p   = k / (k + mu)
    p0_nb = p ** k
    pi = (p0 - p0_nb) / (1.0 - p0_nb) if p0_nb < 0.999999 else 0.0
    return float(np.clip(pi, 0.0, 0.999999)), mu, k


def nb_pmf(mu: float, k: float, xs: np.ndarray) -> np.ndarray:
    p       = k / (k + mu)
    log_p   = math.log(p) if p > 0.0 else float("-inf")
    log_1mp = math.log1p(-p) if p < 1.0 else float("-inf")
    out     = np.zeros(len(xs), dtype=float)
    for i, x_val in enumerate(xs.astype(int)):
        if x_val == 0:
            logpmf = k * log_p
        elif log_1mp == float("-inf"):
            continue  # pmf is 0 here
        else:
            logpmf = (math.lgamma(x_val + k) - math.lgamma(k) - math.lgamma(x_val + 1)
                       + x_val * log_1mp + k * log_p)
        if logpmf > -745.0:  # exp underflows to 0 below this anyway
            out[i] = math.exp(logpmf)
    return out


def zinb_pmf(pi: float, mu: float, k: float, xs: np.ndarray) -> np.ndarray:
    pmf    = (1.0 - pi) * nb_pmf(mu, k, xs)
    pmf[0] = pi + (1.0 - pi) * nb_pmf(mu, k, xs[:1])[0]
    s = pmf.sum()
    if s > 0:
        pmf /= s
    return pmf


# ── MMGBSA dG ─────────────────────────────────────────────────────────────────

def _extract_delta_total(dat_file: Path) -> Optional[float]:
    with dat_file.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if "ΔTOTAL" in line:
                parts = line.split()
                try:
                    idx = parts.index("ΔTOTAL")
                    return float(parts[idx + 1])
                except Exception:
                    floats = []
                    for p in parts:
                        try:
                            floats.append(float(p))
                        except ValueError:
                            pass
                    return floats[0] if floats else None
    return None


def _det_offsets(n: int) -> np.ndarray:
    base = np.array([-0.10, 0.0, 0.10, -0.15, 0.15, 0.20])
    return base[:n] if n <= len(base) else np.linspace(-0.12, 0.12, n)


def scan_mmgbsa(root: Path, cond_states: Sequence[str],
                reps: Sequence[str]) -> pd.DataFrame:
    rows = []
    for cs in cond_states:
        cond, state = cs.rsplit("_", 1)
        for rep in reps:
            for dat in sorted((root / cs / rep / "data").glob("*MMGBSA*.dat")):
                if "decomp" in dat.name.lower():
                    continue
                val = _extract_delta_total(dat)
                if val is not None:
                    rows.append({"condition": cond, "state": state,
                                 "rep": rep, "value": val})
    return pd.DataFrame(rows)


# ── MMGBSA per-residue decomposition ─────────────────────────────────────────

CHAIN_ORDER   = ("A", "C", "B")
CHAIN_LENGTHS = {"A": 372, "C": 372, "B": 176}
CHAIN_GAP     = 20
_RESIDUE_RE    = re.compile(
    r"(?:[A-Z]:)?(?P<chain>[A-Z]):(?P<name>[A-Z0-9]{3}):(?P<num>-?\d+)"
)


def _read_decomp_dat(dat_file: Path) -> pd.DataFrame:
    rows: List[dict] = []
    header_seen = False
    with dat_file.open("r", encoding="utf-8", errors="ignore") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith("Residue,Internal"):
                header_seen = True
                continue
            if not header_seen:
                continue
            if any(line.startswith(s)
                   for s in (",Avg.", "Sidechain", "Backbone", "Total")):
                continue
            if "," not in line:
                continue
            parts = [p.strip() for p in line.split(",")]
            label = parts[0]
            m = _RESIDUE_RE.search(label)
            if not m:
                continue
            try:
                total_avg = (float(parts[16]) if len(parts) >= 17
                             else ([float(p) for p in parts[1:] if p] or [0.0])[-3])
            except (ValueError, IndexError):
                continue
            rows.append({
                "residue_label": label,
                "chain":  m.group("chain"),
                "resnum": int(m.group("num")),
                "TOTAL":  total_avg,
            })
    return pd.DataFrame(rows)


def scan_decomp(root: Path, cond_state: str) -> pd.DataFrame:
    dat_files = list(root.glob(f"{cond_state}/**/*DECOMP*.dat"))
    if not dat_files:
        dat_files = list(root.glob(f"{cond_state.lower()}/**/*decomp*.dat"))
    if not dat_files:
        print(f"  No decomp files for {cond_state} under {root}")
        return pd.DataFrame()
    frames = [df for f in dat_files if not (df := _read_decomp_dat(f)).empty]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def chain_offsets() -> Dict[str, int]:
    off: int = 0
    offsets: Dict[str, int] = {}
    for ch in CHAIN_ORDER:
        offsets[ch] = off
        off += CHAIN_LENGTHS[ch] + CHAIN_GAP
    return offsets


def axis_boundaries() -> List[float]:
    boundaries: List[float] = []
    off = 0.0
    for i, ch in enumerate(CHAIN_ORDER):
        off += CHAIN_LENGTHS[ch] + CHAIN_GAP
        if i < len(CHAIN_ORDER) - 1:
            boundaries.append(off + 1.0)  # "0" position of the next chain
    return boundaries


def apply_protein_axis(ax: plt.Axes, vline_ymin: float = 0.0) -> None:
    off, ticks, labels = 0.0, [], []
    for ch in CHAIN_ORDER:
        tick2 = 259 if ch in ("A", "C") else 176
        specs = [(off + 1, "0"), (off + tick2, str(tick2))]
        ticks.extend(p for p, _ in specs)
        labels.extend(l for _, l in specs)
        off += CHAIN_LENGTHS[ch] + CHAIN_GAP
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels)
    ax.tick_params(axis="x", pad=6)
    boundaries = axis_boundaries()
    for i, b in enumerate(boundaries):
        is_ispg_flda = (i == len(boundaries) - 1)  # last boundary separates IspG-C from FldA-B
        ax.axvline(b,
                   ymin=vline_ymin,
                   linestyle="--" if is_ispg_flda else ":",
                   linewidth=1.4 if is_ispg_flda else 0.8,
                   alpha=0.85 if is_ispg_flda else 0.4,
                   color="black" if is_ispg_flda else "gray",
                   zorder=0)


# ── Salt bridge residue helpers ───────────────────────────────────────────────

def in_ispg(resid: int) -> bool:
    return (ISP_A_START <= resid <= ISP_A_END) or (ISP_B_START <= resid <= ISP_B_END)


def in_flda(resid: int) -> bool:
    return FLD_START <= resid <= FLD_END


# ── Residue map markers ───────────────────────────────────────────────────────

_RM_ISP_SEG1    = 372
_RM_ISP_TOTAL   = 744
_RM_FLD_LEN     = 176
_RM_BOUNDARY    = 372.5
_RM_AXIS_PAD    = 0.6
# Exported: use these in notebook cells so all scatter markers are globally consistent
MARKER_OUTER_DIAM  = float(np.sqrt(44.0))   # ≈ 6.63 pt base outer diameter
MARKER_SCALE       = 1.2                     # applied to outer (and white cap base)
MARKER_MEW         = 1.2                     # outer edge linewidth
MARKER_WHITE_RATIO = 0.5                     # white center cap = 50% of scaled outer diam

_RM_OUTER_DIAM   = MARKER_OUTER_DIAM
_RM_WHITE_DIAM   = MARKER_OUTER_DIAM * MARKER_WHITE_RATIO  # white cap, 50% of outer
_RM_OUTER_MEW    = MARKER_MEW
_RM_MARKER_SCALE = MARKER_SCALE
_RM_BOX          = _RM_OUTER_DIAM + 2.0
_RM_CX           = _RM_BOX / 2.0
_RM_CY           = _RM_BOX / 2.0


def rm_map_ispg(resid: int) -> float:
    if ISP_A_START <= resid <= ISP_A_END:
        return float(resid)
    if ISP_B_START <= resid <= ISP_B_END:
        return float(_RM_ISP_SEG1 + (resid - ISP_B_START + 1))
    return float(resid)


def rm_map_flda(resid: int) -> float:
    return float(resid - FLD_START + 1)


def rm_add_marker(ax: plt.Axes, xp: float, yp: float, *,
                   closed: bool, color: str,
                   alpha: float = 0.95, zorder: int = 3) -> None:
    """
    Render one double-circle marker as a single AnnotationBbox (outer + inner in
    one DrawingArea), preventing adjacent markers from slicing each other.

    closed=True  → solid colour fill + black outer edge
    closed=False → colour fill + black outer edge + white center cap  (donut)
    Both styles match the MMGBSA and ET-coupling scatter markers exactly.
    """
    da = DrawingArea(_RM_BOX, _RM_BOX, clip=False)
    outer = Circle(
        (_RM_CX, _RM_CY), _RM_OUTER_DIAM * _RM_MARKER_SCALE / 2.0,
        facecolor=color,
        edgecolor=OKABE_ITO["black"],
        linewidth=_RM_OUTER_MEW,
        alpha=alpha,
    )
    da.add_artist(outer)
    if not closed:
        inner = Circle(
            (_RM_CX, _RM_CY), _RM_WHITE_DIAM * _RM_MARKER_SCALE / 2.0,
            facecolor="white",
            edgecolor="none",
            linewidth=0,
            alpha=alpha,
        )
        da.add_artist(inner)
    ab = AnnotationBbox(
        da, (xp, yp),
        xycoords="data", frameon=False, pad=0.0,
        box_alignment=(0.5, 0.5),
        zorder=zorder, annotation_clip=False,
    )
    ax.add_artist(ab)


# ── Salt bridge table ─────────────────────────────────────────────────────────

_ISPG_SEQ = (
    "MHNQAPIQRRKSTRIYVGNVPIGDGAPIAVQSMTNTRTTDVEATVNQIKALERVGADIVRVSVPTMDAAEAFKLIKQQVNVPL"
    "VADIHFDYRIALKVAEYGVDCLRINPGNIGNEERIRMVVDCARDKNIPIRIGVNAGSLEKDLQEKYGEPTPQALLESAMRHVD"
    "HLDRLNFDQFKVSVKASDVFLAVESYRLLAKQIDQPLHLGITEAGGARSGAVKSAIGLGLLLSEGIGDTLRVSLAADPVEEIK"
    "VGFDILKSLRIRSRGINFIACPTCSRQEFDVIGTVNALEQRLEDIITPMDVSIIGCVVNGPGEALVSTLGVTGGNKKSGLYED"
    "GVRKDRLDNNDMIDQLEARIRAKASQLDEARRIDVQQVEK"
)
_FLDA_SEQ = (
    "MAITGIFFGSDTGNTENIAKMIQKQLGKDVADVHDIAKSSKEDLEAYDILLLGIPTWYYGEAQCDWDDFFPTLEEIDFNGKL"
    "VALFGCGDQEDYAEYFCDALGTIRDIIEPRGATIVGHWPTAGYHFEASKGLADDDHFVGLAIDEDRQPELTAERVEKWVKQI"
    "SEELHLDEILNA"
)


def _aa_at(seq: str, pos_1based: int) -> str:
    return seq[pos_1based - 1] if 1 <= pos_1based <= len(seq) else "?"


def _ispg_chain_pos(resid: int) -> Tuple[str, int]:
    if ISP_A_START <= resid <= ISP_A_END:
        return "A", resid
    if ISP_B_START <= resid <= ISP_B_END:
        return "B", resid - (ISP_B_START - 1)
    return "?", resid


def _flda_local_pos(resid: int) -> int:
    return resid - FLD_START + 1


def _classify_dominant(open_occ: float, closed_occ: float,
                       min_occ: float = 0.05) -> str:
    a = float(open_occ) >= min_occ
    b = float(closed_occ) >= min_occ
    if a and b:
        return "both"
    if a:
        return "open_only"
    if b:
        return "closed_only"
    return "other"


def build_table_rows(sb_df: pd.DataFrame, occ_a: pd.Series, occ_b: pd.Series,
                     n: int = 50, min_occ: float = 0.05) -> List[dict]:
    """
    Build ranked salt bridge table rows (IspG–FldA pairs only).
    Ranked by max(open_occ, closed_occ) descending.
    """
    ri = sb_df["res_i"].values
    rj = sb_df["res_j"].values
    mask = (
        (np.vectorize(in_ispg)(ri) & np.vectorize(in_flda)(rj)) |
        (np.vectorize(in_flda)(ri) & np.vectorize(in_ispg)(rj))
    )
    df_f = sb_df[mask].reset_index(drop=True)
    oa   = occ_a[mask].values
    ob   = occ_b[mask].values

    pair_mask = (oa >= min_occ) | (ob >= min_occ)
    df_f = df_f[pair_mask].reset_index(drop=True)
    oa   = oa[pair_mask]
    ob   = ob[pair_mask]

    rows: List[dict] = []
    for idx in range(len(df_f)):
        ri_, rj_ = int(df_f.iloc[idx]["res_i"]), int(df_f.iloc[idx]["res_j"])
        ispg_r, flda_r = (ri_, rj_) if in_ispg(ri_) else (rj_, ri_)
        chain, ipos = _ispg_chain_pos(ispg_r)
        fpos = _flda_local_pos(flda_r)
        rows.append({
            "ispg_chain": chain,
            "ispg_pos":   ipos,
            "ispg_aa":    _aa_at(_ISPG_SEQ, ipos),
            "flda_pos":   fpos,
            "flda_aa":    _aa_at(_FLDA_SEQ, fpos),
            "open_occ":   float(oa[idx]),
            "closed_occ": float(ob[idx]),
            "max_occ":    max(float(oa[idx]), float(ob[idx])),
            "dominant":   _classify_dominant(oa[idx], ob[idx], min_occ),
        })
    rows.sort(key=lambda r: (-r["max_occ"], r["ispg_pos"], r["flda_pos"]))
    return rows[:n]


def draw_sb_table(  # kept for backward compatibility — prefer inline cell code
    rows: List[dict],
    outbase: Path,
    color_a: str,
    color_b: str,
    label_a: str,
    label_b: str,
    figsize: Tuple[float, float] = (4.25, 1.85),
    dpi: int = 300,
    formats: Sequence[str] = ("png", "pdf"),
) -> None:
    """
    Draw a salt bridge table panel to image file(s).

    Parameters
    ----------
    rows      : from build_table_rows()
    outbase   : output path without extension
    color_a   : colour for condition A (open / dominant condition)
    color_b   : colour for condition B (closed / dominant condition)
    label_a/b : short label shown in header and Dominant column (e.g. "Open")
    """
    _STATE_COLORS = {
        "open_only":   color_a,
        "closed_only": color_b,
        "both":        OKABE_ITO["bluish_green"],
        "other":       OKABE_ITO["black"],
    }
    _STATE_LABEL = {
        "open_only":   label_a,
        "closed_only": label_b,
        "both":        "Both",
        "other":       "",
    }

    fig, ax = plt.subplots(figsize=figsize, dpi=160)
    ax.set_axis_off()

    _, height_in = figsize
    n = max(1, len(rows))
    top_margin    = 0.15
    bottom_margin = 0.08
    usable_height = 1.0 - top_margin - bottom_margin
    header_units  = 1.85
    row_h         = usable_height / (n + header_units)
    row_h_points  = row_h * height_in * 72.0
    body_fs       = max(6.2, min(10.0, row_h_points * 0.60))
    header_fs     = min(10.1, body_fs * 1.00)

    dom_header = "Dominant\ncondition"
    headers    = ["Rank", "Pair (IspG-FldA)", label_a, label_b, dom_header]

    if figsize[0] <= 4.30:
        header_fs = min(header_fs, 8.8)
        x = [0.00, 0.14, 0.58, 0.70, 0.80]
    else:
        x = [0.00, 0.14, 0.60, 0.72, 0.81]
    x_dot  = x[4] + 0.010
    x_text = x[4] + 0.030
    y = 1.0 - top_margin

    for xi, h in zip(x, headers):
        ax.text(xi, y, h,
                ha=("right" if h in {label_a, label_b} else "left"),
                va="center", transform=ax.transAxes,
                fontsize=header_fs, fontweight="bold", linespacing=0.95)
    ax.plot([0.0, 1.0], [y - row_h * 0.55, y - row_h * 0.55],
            transform=ax.transAxes, color="black", lw=0.9)
    y -= row_h * 1.35

    for rank, r in enumerate(rows, start=1):
        pair = (f"{r['ispg_aa']}{r['ispg_pos']}({r['ispg_chain']})"
                f"-{r['flda_aa']}{r['flda_pos']}")
        dom   = r["dominant"]
        cells = [str(rank), pair,
                 f"{r['open_occ']:.3f}", f"{r['closed_occ']:.3f}",
                 _STATE_LABEL[dom]]

        for col_idx, (xi, cell) in enumerate(zip(x, cells)):
            header = headers[col_idx]
            align  = "right" if header in {label_a, label_b} else "left"
            if header == dom_header:
                dot_ms = max(3.2, body_fs * 0.55)
                color  = _STATE_COLORS[dom]
                if dom == "open_only":
                    ax.plot([x_dot], [y], transform=ax.transAxes,
                            linestyle="None", marker="o",
                            markersize=dot_ms + 1.0, markerfacecolor="none",
                            markeredgecolor="black", markeredgewidth=1.0, zorder=3)
                    ax.plot([x_dot], [y], transform=ax.transAxes,
                            linestyle="None", marker="o",
                            markersize=max(2.2, dot_ms - 0.8),
                            markerfacecolor="white", markeredgecolor=color,
                            markeredgewidth=0.9, zorder=4)
                elif dom == "closed_only":
                    ax.plot([x_dot], [y], transform=ax.transAxes,
                            linestyle="None", marker="o",
                            markersize=dot_ms + 1.0, markerfacecolor=color,
                            markeredgecolor="black", markeredgewidth=0.9,
                            zorder=4)
                else:  # both
                    ax.plot([x_dot], [y], transform=ax.transAxes,
                            linestyle="None", marker="o",
                            markersize=dot_ms, markerfacecolor=color,
                            markeredgecolor="black", markeredgewidth=0.8,
                            zorder=3)
                ax.text(x_text, y, cell, ha="left", va="center",
                        transform=ax.transAxes, fontsize=body_fs)
            else:
                ax.text(xi, y, cell, ha=align, va="center",
                        transform=ax.transAxes, fontsize=body_fs)
        y -= row_h

    ax.plot([0.0, 1.0],
            [max(bottom_margin, y + row_h * 0.55)] * 2,
            transform=ax.transAxes, color="black", lw=0.8, alpha=0.9)

    outbase.parent.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        fig.savefig(outbase.with_suffix(f".{fmt}"), dpi=dpi, bbox_inches="tight")
    plt.close(fig)


# ── Min-distance XVG reader & figure helpers ──────────────────────────────────

PS_TO_NS  = 1e-3
NM_TO_ANG = 10.0


def read_mindis_xvg(path: Path) -> pd.DataFrame:
    """Read a GROMACS min-distance .xvg, return DataFrame with time_ns and dist_ang."""
    lines = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith(("#", "@")):
                continue
            lines.append(s)
    df = pd.read_csv(_SIO("\n".join(lines)), sep=r"\s+", header=None,
                     names=["time_ps", "dist_nm"])
    df["time_ns"]  = df["time_ps"] * PS_TO_NS
    df["dist_ang"] = df["dist_nm"] * NM_TO_ANG
    return df


def mindis_trace_axes(threshold: Optional[float] = None,
                      figsize: Tuple[float, float] = (2.5, 2.0)) -> Tuple[plt.Figure, plt.Axes]:
    """Create axes styled for a per-replicate donor-acceptor distance time trace."""
    fig, ax = plt.subplots(figsize=figsize)
    ax.set_xlabel("Time (ns)")
    ax.set_ylabel("Donor–acceptor distance (Å)")
    if threshold is not None:
        ax.axhline(threshold, color=GRID_COLOR, linewidth=0.8, linestyle="--", alpha=0.7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.0)
    ax.spines["bottom"].set_linewidth(1.0)
    ax.tick_params(top=False, right=False)
    ax.yaxis.grid(True, linewidth=0.5, alpha=0.25)
    ax.set_axisbelow(True)
    return fig, ax


# ── Cluster medioid loading ───────────────────────────────────────────────────

def load_medioid_data(medioid_root: Path, cond_states: Sequence[str],
                      reps: Sequence[str]) -> pd.DataFrame:
    """
    Load cluster_mmgbsa_summary.csv from
      <medioid_root>/<cond_state>/<rep>/cluster_mmgbsa_summary.csv

    Returns DataFrame with columns including:
      cond_state, condition, state, replicate,
      cofactor_distance_A, decay_rate, mmgbsa_total_kcal_mol, cluster_size
    """
    frames: List[pd.DataFrame] = []
    for cs in cond_states:
        for rep in reps:
            csv_path = medioid_root / cs / rep / "cluster_mmgbsa_summary.csv"
            if not csv_path.exists():
                print(f"  Missing medioid CSV: {csv_path}")
                continue
            df = pd.read_csv(csv_path)
            df["cond_state"] = cs
            frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def _pdb_coords(pdb_path: Path, resname: str, chain: Optional[str] = None) -> np.ndarray:
    """Return (N, 3) array of atom coords for *resname* (optionally filtered by *chain*)."""
    coords: List[List[float]] = []
    with open(pdb_path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            if line[17:20].strip() != resname:
                continue
            if chain is not None and line[21] != chain:
                continue
            try:
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            except ValueError:
                pass
    return np.array(coords) if coords else np.empty((0, 3))


def compute_da_distance_from_pdb(pdb_path: Path) -> float:
    """Minimum distance (Å) between FMN (any chain) and the nearest [4Fe-4S] cluster (chain A or C).

    The cluster residue name depends on the redox state: FEO (oxidised, e.g. NHQ)
    or FER (reduced, e.g. NSQ).
    """
    fmn = _pdb_coords(pdb_path, "FMN")   # FMN chain varies by condition (D or F)
    feo_a = np.vstack([_pdb_coords(pdb_path, name, chain="A") for name in ("FEO", "FER")])
    feo_c = np.vstack([_pdb_coords(pdb_path, name, chain="C") for name in ("FEO", "FER")])

    if fmn.size == 0:
        return float("nan")

    dists = []
    for feo in (feo_a, feo_c):
        if feo.size == 0:
            continue
        diff = fmn[:, None, :] - feo[None, :, :]          # (M, N, 3)
        dists.append(float(np.sqrt((diff ** 2).sum(axis=2)).min()))
    return min(dists) if dists else float("nan")


def load_pathways_data(
    pathways_csv: Path,
    outputs_root: Path,
    cond_states: Sequence[str],
) -> pd.DataFrame:
    """Load pathways_data.csv and attach donor–acceptor distance from cluster PDB files.

    PDB files are expected at:
      <outputs_root>/<condition>/<replicate>/rmsd_middle_top20_reps_dry/Cluster_XXXX_dry.pdb

    Returns DataFrame with columns:
      condition, state, replicate, cluster_id, decay_rate, cofactor_distance_A, cond_state
    """
    df = pd.read_csv(pathways_csv)
    df = df[df["condition"].isin(cond_states)].copy()

    da_dists: List[float] = []
    for _, row in df.iterrows():
        pdb_dir = (outputs_root / row["condition"] / row["replicate"]
                   / "rmsd_middle_top20_reps_dry")
        pdb_path = pdb_dir / f"Cluster_{int(row['cluster_id']):04d}_dry.pdb"
        da_dists.append(compute_da_distance_from_pdb(pdb_path) if pdb_path.exists()
                        else float("nan"))

    df["cofactor_distance_A"] = da_dists
    df["cond_state"] = df["condition"]
    return df.reset_index(drop=True)


# ── Plot helpers ──────────────────────────────────────────────────────────────

def configure_log_y_ticks(ax: plt.Axes) -> None:
    """Configure log-scale y-axis with major and minor ticks."""
    ax.yaxis.set_major_locator(LogLocator(base=10.0, subs=(1.0,), numticks=12))
    ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10.0))
    ax.yaxis.set_minor_locator(
        LogLocator(base=10.0, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.tick_params(axis="y", which="minor", length=2.4, width=0.7)


# ── Contact loading ───────────────────────────────────────────────────────────

def build_contacts_csv(
    contacts_rep_root: Dict[str, Path],
    conditions: Sequence[str],
    reps: Sequence[str],
    contacts_csv: Path,
) -> None:
    """Build the wide-format saltbridge contacts CSV from per-replicate edge lists.

    Reads edge_list_by_type.tsv for each (condition, replicate), pivots to wide
    format with columns res_i, res_j, <cond>_<rep>_occ, and writes *contacts_csv*.
    Skips if the file already exists.
    """
    if contacts_csv.exists():
        print(f"Using existing contacts CSV: {Path(contacts_csv).name}")
        return
    frames: Dict[str, pd.DataFrame] = {}
    for cs in conditions:
        for rep in reps:
            tsv = contacts_rep_root[cs] / rep / "edge_list_by_type.tsv"
            if not tsv.exists():
                print(f"  Missing: {tsv}")
                continue
            raw = pd.read_csv(tsv, sep="\t")
            sb = raw[raw["interaction_type"] == "saltbridge"][
                ["residA", "residB", "occupancy"]
            ].copy()
            sb = sb.rename(columns={"residA": "res_i", "residB": "res_j",
                                    "occupancy": f"{cs}_{rep}_occ"})
            frames[f"{cs}_{rep}"] = sb.set_index(["res_i", "res_j"])
    if frames:
        wide = pd.concat(frames.values(), axis=1).reset_index().fillna(0.0)
        contacts_csv.parent.mkdir(parents=True, exist_ok=True)
        wide.to_csv(contacts_csv, index=False)
        print(f"Saved {len(wide)} salt bridge pairs → {contacts_csv}")
    else:
        print("No edge list data found — check contacts_rep_root.")


def load_contacts(csv_path: Path) -> pd.DataFrame:
    """Load a salt bridge contacts CSV (wide format with per-rep occupancy cols)."""
    return pd.read_csv(csv_path)


# ── Cluster scatter plot constants & base axes ────────────────────────────────

GRID_COLOR  = "#D9D9CC"
SPINE_COLOR = "#222222"
FIGSIZE_SCALE = 0.70
STATE_MARKERS: Dict[str, str] = {"open": "^", "closed": "s"}


def base_axes(xlabel: str, ylabel: str,
              figsize: Tuple[float, float]) -> Tuple[plt.Figure, plt.Axes]:
    """Create a publication-style figure/axes with standard grid and spine styling."""
    scaled = tuple(d * FIGSIZE_SCALE for d in figsize)
    fig, ax = plt.subplots(figsize=scaled)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", linewidth=0.75, alpha=0.55, color=GRID_COLOR)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(SPINE_COLOR)
    ax.spines["bottom"].set_color(SPINE_COLOR)
    ax.tick_params(top=False, right=False)
    return fig, ax


# ── MMGBSA jitter offsets ─────────────────────────────────────────────────────

def jitter_offsets(n: int, jitter: float = 0.07) -> np.ndarray:
    """
    Return n horizontal jitter offsets for MMGBSA scatter plots.
    Scaled by *jitter* (default 0.07 matches the Figure 3 notebook setting).
    """
    base = np.array([-0.10, 0.0, 0.10, -0.15, 0.15, 0.20])
    raw = base[:n] if n <= len(base) else np.linspace(-0.12, 0.12, n)
    return raw * jitter


# ── RMSF helper functions (Figure 3 notebook) ─────────────────────────────────

from io import StringIO as _SIO  # noqa: E402  (kept with its usage group)


def f3_read_xvg(path: Path) -> pd.DataFrame:
    """
    Read a GROMACS .xvg file for RMSF plots, skipping blank / comment lines.
    Returns a DataFrame with columns x, y.
    """
    lines = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith(("#", "@")):
                continue
            lines.append(s)
    return pd.read_csv(_SIO("\n".join(lines)), sep=r'\s+',
                       header=None, names=['x', 'y'])


def f3_xvg_target(stem: str, cs: str, rep: str) -> str:
    """
    Derive a short target label from an XVG file stem by stripping known tokens
    (RMSF/rmsf, condition name, state, replicate).
    """
    cond, state = cs.rsplit('_', 1)
    skip = {"RMSF", "rmsf", cond, state, rep}
    parts = [t for t in stem.split('_') if t.lower() not in {s.lower() for s in skip}]
    return '_'.join(parts) if parts else 'all'


def f3_stitch_rmsf(df: pd.DataFrame) -> pd.DataFrame:
    """
    Stitch a raw per-chain RMSF DataFrame into a continuous A→C→B plot layout.
    Segments are detected by x-resets; the file order is assumed to be A, B, C.

    Uses the module-level RMSF_CHAIN_ORDER and RMSF_GAP constants.
    """
    x = df['x'].to_numpy()
    starts = [0] + [i for i in range(1, len(x)) if x[i] < x[i - 1]]
    ends = starts[1:] + [len(df)]
    segs = [df.iloc[starts[i]:ends[i]].copy() for i in range(len(starts))]
    if len(segs) >= 3:
        sA = segs[0]
        sB = segs[1]
        sC = pd.concat(segs[2:], ignore_index=True)
    else:
        sA = segs[0] if len(segs) > 0 else df.iloc[0:0].copy()
        sB = segs[1] if len(segs) > 1 else df.iloc[0:0].copy()
        sC = df.iloc[0:0].copy()
    labeled = {"A": sA, "B": sB, "C": sC}
    for ch, seg in labeled.items():
        seg["chain"] = ch
        if not seg.empty:
            seg["x_chain"] = seg["x"] - float(seg["x"].iloc[0]) + 1.0
    parts: List[pd.DataFrame] = []
    offset = 0.0
    for i, ch in enumerate(RMSF_CHAIN_ORDER):
        seg = labeled[ch].copy()
        if seg.empty:
            continue
        seg["x_plot"] = seg["x_chain"] + offset
        parts.append(seg)
        offset = float(seg["x_plot"].max())
        if i < len(RMSF_CHAIN_ORDER) - 1:
            offset += float(RMSF_GAP)
    return pd.concat(parts, ignore_index=True) if parts else df.iloc[0:0]


def f3_rmsf_ax() -> Tuple[plt.Figure, plt.Axes]:
    """
    Create a standard RMSF figure/axes with A→C→B chain tick labels and
    dotted chain-boundary vertical lines.
    """
    fig, ax = plt.subplots(figsize=(3.5, 2.2))
    ax.set_xlabel("Residue index")
    ax.set_ylabel("RMSF (nm)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ticks: List[float] = [1.0]
    labels: List[str] = ['1']
    offset = 0.0
    for i, ch in enumerate(RMSF_CHAIN_ORDER):
        L = float(RMSF_CHAIN_LENGTHS[ch])
        ticks.append(offset + L)
        labels.append(str(int(L)))
        offset += L
        if i < len(RMSF_CHAIN_ORDER) - 1:
            ax.axvline(offset + RMSF_GAP / 2.0,
                       ls=':', lw=0.8, alpha=0.5, color='black')
            offset += float(RMSF_GAP)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels)
    return fig, ax


def f3_plot_rmsf_chains(ax: plt.Axes, stitched: pd.DataFrame,
                         color: str, alpha: float = 0.85,
                         lw: float = 1.0, label: Optional[str] = None) -> None:
    """
    Plot each chain segment of a stitched RMSF DataFrame on *ax*.
    Only the first chain segment gets the *label* so the legend stays clean.
    """
    first = True
    for ch in RMSF_CHAIN_ORDER:
        seg = stitched[stitched["chain"] == ch].sort_values("x_plot")
        if seg.empty:
            continue
        ax.plot(seg["x_plot"], seg["y"], color=color, alpha=alpha,
                linewidth=lw, label=label if first else None)
        first = False