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


import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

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

# Subdirectories that hold input data, not predicted models
_SKIP_DIRS = {"templates", "msas", "dimer_building"}

# Crystal-structure copies placed inside method folders as Modeller/Boltz2 input
_SKIP_FILENAMES = {
    "2y0f.pdb", "4g9p.pdb",
    "2y0f_onechain.pdb", "4g9p_onechain.pdb",
    "2y0f.cif", "4g9p.cif",
}


def _rmsd_method_name(model_path: Path, root: Path) -> str:
    """Return the fine-grained method label (matches METHOD_POOL keys) for a model file.

    Boltz2 is split by output folder:
      output_ecoli/         -> Boltz2_notemplated
      output_ecoli_2y0f/    -> Boltz2_2y0f
      output_ecoli_4g9p/    -> Boltz2_4g9p

    Homology modelling is split by run folder:
      runs/open/...         -> Homology_open
      runs/closed/...       -> Homology_closed

    Robetta is split by subfolder/filename:
      *2y0f*                -> Robetta_2y0f
      *4g9p*                -> Robetta_4g9p
      otherwise              -> Robetta_notemplated
    """
    parts = model_path.relative_to(root).parts
    top = parts[0]

    if top.lower() == "boltz2" and len(parts) > 1:
        sub = parts[1].lower()
        if "2y0f" in sub:
            return "Boltz2_2y0f"
        if "4g9p" in sub:
            return "Boltz2_4g9p"
        return "Boltz2_notemplated"

    if top.lower() == "homology_modeling_ispg":
        if "open" in parts:
            return "Homology_open"
        if "closed" in parts:
            return "Homology_closed"
        return top

    if top.lower() == "robetta":
        path_str = "/".join(p.lower() for p in parts)
        if "2y0f" in path_str:
            return "Robetta_2y0f"
        if "4g9p" in path_str:
            return "Robetta_4g9p"
        return "Robetta_notemplated"

    return top


def _repo_relative(p: Path) -> str:
    """Return *p* as a POSIX-style path relative to the repo root, for display/storage.

    Falls back to the bare filename if *p* isn't under the repo root (e.g. a
    different drive), so absolute, machine-specific paths never end up in
    printed messages or cached CSVs.
    """
    repo_root = Path(__file__).resolve().parents[2]
    try:
        return p.resolve().relative_to(repo_root).as_posix()
    except ValueError:
        return p.name


def _find_rmsd_model_files(root: Path, methods: List[str]) -> List[Path]:
    """Find all PDB/CIF model files under the requested method folders.

    Excludes files in _SKIP_DIRS (AF3 template hits, MSA files, dimer builds)
    and exact filenames in _SKIP_FILENAMES (crystal-structure input copies).
    """
    model_files: List[Path] = []
    for folder in methods:
        folder_path = root / folder
        if not folder_path.exists():
            print(f"  [WARN] Folder not found, skipping: {_repo_relative(folder_path)}")
            continue
        for pattern in ("*.pdb", "*.cif"):
            for path in sorted(folder_path.rglob(pattern)):
                if _SKIP_DIRS.intersection(path.parts):
                    continue
                if path.name.lower() in _SKIP_FILENAMES:
                    continue
                model_files.append(path)
    return model_files


def _cealign_rmsd(ref_pdb: Path, model_pdb: Path, pymol_cmd) -> List[Tuple[float, int, int]]:
    """Load two structures into PyMOL and return a list of (RMSD, aligned_residues, state).

    PDB files with multiple MODEL records are loaded as multi-state objects; each
    state is aligned separately so all models in the file are captured. The CE
    algorithm operates on Cα atoms only ('name CA').
    """
    pymol_cmd.delete("all")
    pymol_cmd.load(str(ref_pdb), "ref")
    pymol_cmd.load(str(model_pdb), "mobile")
    n_states = pymol_cmd.count_states("mobile")
    results = []
    for state in range(1, n_states + 1):
        result = pymol_cmd.cealign(
            "ref and name CA", "mobile and name CA",
            target_state=1, mobile_state=state,
        )
        results.append((float(result["RMSD"]), int(result["alignment_length"]), state))
    return results


def _compare_model_to_reference(
    model_pdb: Path,
    root: Path,
    references: Dict[str, Dict],
    ref_key: str,
    pymol_cmd,
) -> List[dict]:
    """Run CEalign RMSD for one model against one reference conformation.

    Returns one row per MODEL record in the PDB (multi-state PDBs produce
    multiple rows; single-model PDBs produce exactly one).
    """
    ref_info = references[ref_key]
    state_results = _cealign_rmsd(ref_info["pdb"], model_pdb, pymol_cmd)
    rows = []
    for rmsd, n_aligned, state in state_results:
        rows.append({
            "method": _rmsd_method_name(model_pdb, root),
            "model_path": _repo_relative(model_pdb),
            "model_state": state,
            "comparison_conformation": ref_info["conformation"],
            "n_ca_residues_used": n_aligned,
            "ca_rmsd_aligned_core": rmsd,
        })
    return rows


def load_rmsd_data(
    structure_root: Path,
    methods: List[str],
    out_dir: Path,
    ref_open: Path,
    ref_closed: Path,
) -> pd.DataFrame:
    """Load Cα RMSD results from cache CSV, or compute them via PyMOL CEalign.

    Every predicted monomer model found recursively under each of `methods`'
    folders in `structure_root` is compared against BOTH crystal references
    (ref_open = 2Y0F, ref_closed = 4G9P) using PyMOL's cealign command, matching
    the methodology described in the manuscript (CE-align, PyMOL 3, Cα atoms).

    Requires the `pymol2` package (PyMOL's Python API), e.g.:
        conda install -c conda-forge pymol-open-source
    """
    rmsd_cache = out_dir / "rmsd" / "rmsd_results.csv"
    if rmsd_cache.exists():
        return pd.read_csv(rmsd_cache)

    try:
        import pymol2
    except ImportError as exc:
        raise ImportError(
            "pymol2 is required to compute Cα RMSD via PyMOL CEalign and is not "
            "installed in this environment. Install it (e.g. `conda install -c "
            f"conda-forge pymol-open-source`) or supply a pre-computed cache at "
            f"{_repo_relative(rmsd_cache)}."
        ) from exc

    references = {
        "open":   {"pdb": ref_open,   "conformation": "open"},
        "closed": {"pdb": ref_closed, "conformation": "closed"},
    }
    model_files = _find_rmsd_model_files(structure_root, methods)
    if not model_files:
        raise FileNotFoundError(
            f"No model .pdb/.cif files found under {_repo_relative(structure_root)} "
            f"for methods {methods}."
        )

    results: List[dict] = []
    failed: List[dict] = []
    with pymol2.PyMOL() as p:
        for model_pdb in model_files:
            try:
                for ref_key in ("open", "closed"):
                    results.extend(_compare_model_to_reference(
                        model_pdb, structure_root, references, ref_key, p.cmd))
                print(f"  [OK] {_repo_relative(model_pdb)}")
            except Exception as exc:
                failed.append({"model_path": _repo_relative(model_pdb), "error": str(exc)})
                print(f"  [FAIL] {_repo_relative(model_pdb)}: {exc}")

    df = pd.DataFrame(results)
    rmsd_cache.parent.mkdir(parents=True, exist_ok=True)
    if not df.empty:
        df.to_csv(rmsd_cache, index=False)
    if failed:
        pd.DataFrame(failed).to_csv(rmsd_cache.parent / "failed_models.csv", index=False)
    return df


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
    # all tables: minimum distance from any FMN heavy atom to the cluster atom FE4 (the paper's filter metric);
    # (the N5_* tables in Docking/, measured from FMN atom N5 only, are not used here)
    dist_files = {
        "fmn_fe4_mindist_Boltz2.csv":       "Boltz2",
        "fmn_fe4_mindist_Chai1.csv":        "Chai1",
        "fmn_fe4_mindist_ZDOCK_open.csv":   "ZDOCK_open",
        "fmn_fe4_mindist_ZDOCK_closed.csv": "ZDOCK_closed",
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