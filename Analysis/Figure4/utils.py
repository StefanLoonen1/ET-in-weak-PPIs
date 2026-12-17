#!/usr/bin/env python3
"""
utils.py — Helper functions for Figure 3 (nhq_open vs nhq_closed).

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


def occ_columns(df: pd.DataFrame, cond_state: str) -> List[str]:
    pat = re.compile(rf"^{re.escape(cond_state)}_rep[0-9]+_occ$")
    return [c for c in df.columns if pat.match(c)]


def mean_occ(df: pd.DataFrame, cond_state: str) -> pd.Series:
    cols = occ_columns(df, cond_state)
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

def extract_delta_total(dat_file: Path) -> Optional[float]:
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


def scan_mmgbsa(root: Path, cond_states: Sequence[str],
                reps: Sequence[str]) -> pd.DataFrame:
    rows = []
    for cs in cond_states:
        cond, state = cs.rsplit("_", 1)
        for rep in reps:
            for dat in sorted((root / cs / rep / "data").glob("*MMGBSA*.dat")):
                if "decomp" in dat.name.lower():
                    continue
                val = extract_delta_total(dat)
                if val is not None:
                    rows.append({"condition": cond, "state": state,
                                 "rep": rep, "value": val})
    return pd.DataFrame(rows)


# ── MMGBSA per-residue decomposition ─────────────────────────────────────────

CHAIN_ORDER   = ("A", "C", "B")
CHAIN_LENGTHS = {"A": 372, "C": 372, "B": 176}
CHAIN_GAP     = 30
_RESIDUE_RE    = re.compile(
    r"(?:[A-Z]:)?(?P<chain>[A-Z]):(?P<name>[A-Z0-9]{3}):(?P<num>-?\d+)"
)


def read_decomp_dat(dat_file: Path) -> pd.DataFrame:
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
    frames = [df for f in dat_files if not (df := read_decomp_dat(f)).empty]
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
            boundaries.append(off + 1.0)
    return boundaries


import matplotlib.pyplot as _plt


def apply_protein_axis(ax: _plt.Axes, vline_ymin: float = 0.0) -> None:
    """Apply chain-segmented x-axis ticks and boundary vlines to *ax*."""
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
    for i, b in enumerate(axis_boundaries()):
        is_last = (i == len(axis_boundaries()) - 1)
        ax.axvline(b, ymin=vline_ymin,
                   linestyle="--" if is_last else ":",
                   linewidth=1.4 if is_last else 0.8,
                   alpha=0.85 if is_last else 0.4,
                   color="black" if is_last else "gray",
                   zorder=0)


# ── Salt bridge residue helpers ───────────────────────────────────────────────

def in_ispg(resid: int) -> bool:
    return (ISP_A_START <= resid <= ISP_A_END) or (ISP_B_START <= resid <= ISP_B_END)


def in_flda(resid: int) -> bool:
    return FLD_START <= resid <= FLD_END


# ── Cluster medioid loading ───────────────────────────────────────────────────

def pdb_coords(pdb_path: Path, resnames: Sequence[str],
                chain: Optional[str] = None) -> np.ndarray:
    """Return (N, 3) array of heavy-atom xyz for any residue in *resnames*."""
    coords: List[List[float]] = []
    with open(pdb_path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            if line[17:20].strip() not in resnames:
                continue
            if chain is not None and line[21] != chain:
                continue
            try:
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            except ValueError:
                pass
    return np.array(coords) if coords else np.empty((0, 3))


def compute_da_distance_from_pdb(pdb_path: Path) -> float:
    """Min distance (Å) between FMN (any chain) and nearest Fe4S4 cluster (chain A or C).

    Handles both FEO (nhq/ahq redox states) and FER (nsq/ox/asq states).
    """
    fmn   = pdb_coords(pdb_path, ["FMN"])
    fes_a = pdb_coords(pdb_path, ["FEO", "FER"], chain="A")
    fes_c = pdb_coords(pdb_path, ["FEO", "FER"], chain="C")
    if fmn.size == 0:
        return float("nan")
    dists = []
    for fes in (fes_a, fes_c):
        if fes.size == 0:
            continue
        diff = fmn[:, None, :] - fes[None, :, :]
        dists.append(float(np.sqrt((diff ** 2).sum(axis=2)).min()))
    return min(dists) if dists else float("nan")


def load_pathways_data(pathways_csv: Path, outputs_root: Path,
                       cond_states: Sequence[str]) -> pd.DataFrame:
    """Load pathways_data.csv and attach donor–acceptor distances from cluster PDBs."""
    df = pd.read_csv(pathways_csv)
    df = df[df["condition"].isin(cond_states)].copy()
    da_dists = []
    for _, row in df.iterrows():
        pdb_dir  = outputs_root / row["condition"] / row["replicate"] / "rmsd_middle_top20_reps_dry"
        pdb_path = pdb_dir / f"Cluster_{int(row['cluster_id']):04d}_dry.pdb"
        da_dists.append(
            compute_da_distance_from_pdb(pdb_path) if pdb_path.exists() else float("nan")
        )
    df["cofactor_distance_A"] = da_dists
    df["cond_state"] = df["condition"]
    return df.reset_index(drop=True)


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


# ── Contact loading ───────────────────────────────────────────────────────────

def build_contacts_csv(
    contacts_rep_root: Dict[str, Path],
    conditions: Sequence[str],
    reps: Sequence[str],
    contacts_csv: Path,
    interaction_type: str = "saltbridge",
) -> None:
    """Build a wide-format contacts CSV from per-replicate edge lists.

    Reads edge_list_by_type.tsv for each (condition, replicate), filters to
    *interaction_type*, pivots to wide format, and writes *contacts_csv*.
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
            sb = raw[raw["interaction_type"] == interaction_type][
                ["residA", "residB", "occupancy"]
            ].copy()
            col = f"{cs}_{rep}_occ"
            sb = sb.rename(columns={"residA": "res_i", "residB": "res_j",
                                    "occupancy": col})
            frames[f"{cs}_{rep}"] = sb.set_index(["res_i", "res_j"])
    if frames:
        wide = pd.concat(frames.values(), axis=1).reset_index().fillna(0.0)
        contacts_csv.parent.mkdir(parents=True, exist_ok=True)
        wide.to_csv(contacts_csv, index=False)
        print(f"Saved {len(wide)} {interaction_type} pairs → {contacts_csv}")
    else:
        print(f"No edge list data found for {interaction_type}.")


def load_contacts(csv_path: Path) -> pd.DataFrame:
    """Load a salt bridge contacts CSV (wide format with per-rep occupancy cols)."""
    return pd.read_csv(csv_path)


# ── Salt-bridge helpers (thin wrappers / extras) ──────────────────────────────

def sb_occ_cols(df: pd.DataFrame, cond_state: str) -> List[str]:
    """Return per-rep occupancy column names for *cond_state* (e.g. nhq_open_rep1_occ)."""
    import re as _re
    pat = _re.compile(rf"^{_re.escape(cond_state)}_rep[0-9]+_occ$")
    return [c for c in df.columns if pat.match(c)]


def sb_mean_occ(df: pd.DataFrame, cond_state: str) -> pd.Series:
    """Mean per-rep occupancy for *cond_state*; falls back to single-occ column."""
    cols = sb_occ_cols(df, cond_state)
    if cols:
        return df[cols].mean(axis=1)
    if f"{cond_state}_occ" in df.columns:
        return df[f"{cond_state}_occ"]
    raise KeyError(f"No occupancy columns found for {cond_state!r}")


def flda_pos(resid: int) -> int:
    """1-based position within FldA for a complex residue id."""
    return resid - FLD_START + 1


def ispg_pos(resid: int) -> int:
    """Continuous IspG position (chain A: 1-372, chain B continues from 373)."""
    if ISP_A_START <= resid <= ISP_A_END:
        return resid
    if ISP_B_START <= resid <= ISP_B_END:
        return resid - (ISP_B_START - 1)
    return resid


def sb_get_top(df: pd.DataFrame, cond_state: str, n: int = 5) -> pd.DataFrame:
    """Return top-*n* salt bridge pairs by mean occupancy for *cond_state*."""
    occ = sb_mean_occ(df, cond_state)
    result = df[["res_i", "res_j"]].copy()
    for col in ("role_i", "role_j", "resname_i", "resname_j"):
        if col in df.columns:
            result[col] = df[col]
    result["mean_occ"] = occ.values
    result = result.sort_values("mean_occ", ascending=False).head(n).reset_index(drop=True)
    result.insert(0, "rank", result.index + 1)
    return result


# ── Subprocess / XVG plotting helper ─────────────────────────────────────────

import subprocess as _subprocess
import os as _os


def run_plotting(measure: str, plotting_script: Path, xvg_data_root: Path,
                 out_dir: Path) -> None:
    """Run the external plotting.py script for *measure*."""
    cmd = [
        "python", str(plotting_script),
        "--root",     str(xvg_data_root),
        "--out",      str(out_dir),
        "--measures", measure,
    ]
    print(f"Running {measure} plots…")
    env = {**_os.environ}
    res = _subprocess.run(cmd, capture_output=True, text=True, env=env)
    if res.returncode != 0:
        print("STDERR:", res.stderr[-800:])
    else:
        print(f"  → {out_dir}")


# ── min-distance XVG reader & figure helper ───────────────────────────────────

PS_TO_NS   = 1e-3
NM_TO_ANG  = 10.0


def read_mindis_xvg(path: Path) -> pd.DataFrame:
    """Read a GROMACS min-distance .xvg, return DataFrame with time_ns and dist_ang."""
    from io import StringIO as _StringIO
    lines = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith(("#", "@")):
                continue
            lines.append(s)
    df = pd.read_csv(_StringIO("\n".join(lines)), sep=r"\s+", header=None,
                     names=["time_ps", "dist_nm"])
    df["time_ns"]  = df["time_ps"] * PS_TO_NS
    df["dist_ang"] = df["dist_nm"] * NM_TO_ANG
    return df


def mindis_pdf_axes(figsize: Tuple[float, float] = (2.5, 2.0)) -> Tuple[_plt.Figure, _plt.Axes]:
    """Create matplotlib axes styled for a donor-acceptor distance density plot."""
    fig, ax = _plt.subplots(figsize=figsize)
    ax.set_xlabel("Donor–acceptor distance (Å)")
    ax.set_ylabel("Density")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.0)
    ax.spines["bottom"].set_linewidth(1.0)
    ax.tick_params(top=False, right=False)
    ax.xaxis.grid(True, linewidth=0.5, alpha=0.25)
    ax.set_axisbelow(True)
    return fig, ax


def plot_mindis_pdf(ax: _plt.Axes, vals: np.ndarray, color: str,
                    dist_range: Tuple[float, float] = (4.0, 26.0), n_bins: int = 44,
                    lw: float = 2.0, label: Optional[str] = None) -> None:
    """Plot a step-histogram density of donor-acceptor distances onto *ax*."""
    bins = np.linspace(dist_range[0], dist_range[1], n_bins + 1)
    hist, edges = np.histogram(vals, bins=bins, density=True)
    centers = (edges[:-1] + edges[1:]) / 2
    ax.step(centers, hist, where="mid", color=color, linewidth=lw, alpha=0.90, label=label)


def read_xvg_xy(path: Path) -> pd.DataFrame:
    """Read a 2-column .xvg (residue, RMSF) and return a DataFrame with x/y columns."""
    from io import StringIO as _StringIO
    lines = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith(("#", "@")):
                continue
            lines.append(s)
    return pd.read_csv(_StringIO("\n".join(lines)), sep=r"\s+", header=None,
                       names=["x", "y"])


def xvg_target(stem: str, cs: str, rep: str, measure: str) -> str:
    """Extract a short 'target' label from an xvg filename stem."""
    cond, state = cs.rsplit("_", 1)
    skip = {measure, cond, state, rep}
    parts = [t for t in stem.split("_") if t.lower() not in skip]
    return "_".join(parts) if parts else "all"


def stitch_rmsf_inline(df: pd.DataFrame) -> pd.DataFrame:
    """
    Stitch a raw RMSF DataFrame that may reset its x-axis up to 3 times.
    Segment order in file: A, B, C  (different from the rmsf_stitch A/C/B order).
    Returns df with added chain, x_chain, x_plot columns.
    """
    x = df["x"].to_numpy()
    starts = [0] + [i for i in range(1, len(x)) if x[i] < x[i - 1]]
    ends   = starts[1:] + [len(df)]
    segs   = [df.iloc[starts[i]:ends[i]].copy() for i in range(len(starts))]
    if len(segs) >= 3:
        sA, sB = segs[0], segs[1]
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


# ── ZINB fitting (MLE via Nelder-Mead, complement to moment-based fit_zinb_moment) ──

def zinb_nll(params: Sequence[float], counts: np.ndarray) -> float:
    """Negative log-likelihood for a ZINB distribution (used with scipy.optimize)."""
    from scipy.special import gammaln as _gammaln
    logit_pi, log_mu, log_r = params
    pi = 1.0 / (1.0 + np.exp(-logit_pi))
    mu = np.exp(log_mu)
    r  = np.exp(log_r)
    p  = r / (r + mu)
    n_zeros = int(np.sum(counts == 0))
    nz      = counts[counts > 0]
    log_p0  = np.log(np.clip(
        pi + (1.0 - pi) * np.exp(r * np.log(np.clip(p, 1e-300, None))),
        1e-300, None))
    ll = n_zeros * log_p0
    if len(nz):
        log_nb = (_gammaln(nz + r) - _gammaln(r) - _gammaln(nz + 1.0)
                  + r * np.log(np.clip(p, 1e-300, None))
                  + nz * np.log(np.clip(1.0 - p, 1e-300, None)))
        ll += np.sum(np.log(np.clip(1.0 - pi, 1e-300, None)) + log_nb)
    return -ll


def fit_zinb_mle(counts: np.ndarray) -> Optional[Tuple[float, float, float]]:
    """
    Fit a Zero-Inflated Negative Binomial to *counts* via MLE (Nelder-Mead).
    Returns (pi, mu, r) or None if fitting fails or too few data points.
    """
    from scipy.optimize import minimize as _minimize
    counts = np.asarray(counts, dtype=float)
    counts = counts[np.isfinite(counts)]
    if len(counts) < 5:
        return None
    mu0  = max(float(np.mean(counts)), 0.5)
    var0 = max(float(np.var(counts, ddof=1)), mu0 + 0.01)
    r0   = max(mu0 ** 2 / (var0 - mu0), 0.1)
    pi0  = float(np.clip(np.mean(counts == 0), 1e-4, 1 - 1e-4))
    x0   = [np.log(pi0 / (1.0 - pi0)), np.log(mu0), np.log(r0)]
    try:
        res = _minimize(zinb_nll, x0, args=(counts,), method="Nelder-Mead",
                        options={"maxiter": 10000, "xatol": 1e-5, "fatol": 1e-5})
        return (float(1.0 / (1.0 + np.exp(-res.x[0]))),
                float(np.exp(res.x[1])),
                float(np.exp(res.x[2])))
    except Exception:
        return None


def zinb_pmf_mle(k: np.ndarray, pi: float, mu: float,
                 r: float) -> np.ndarray:
    """Evaluate ZINB PMF at integer values *k* (MLE-parameterised)."""
    from scipy.special import gammaln as _gammaln
    k = np.asarray(k, dtype=float)
    p = r / (r + mu)
    return np.clip(np.where(
        k == 0,
        pi + (1.0 - pi) * np.exp(r * np.log(np.clip(p, 1e-300, None))),
        (1.0 - pi) * np.exp(
            _gammaln(k + r) - _gammaln(r) - _gammaln(k + 1.0)
            + r * np.log(np.clip(p, 1e-300, None))
            + k * np.log(np.clip(1.0 - p, 1e-300, None)))
    ), 0, None)