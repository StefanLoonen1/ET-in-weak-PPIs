#!/usr/bin/env python3
from __future__ import annotations

import sys as _sys
import pathlib as _pathlib
_sys.path.insert(0, str(_pathlib.Path(__file__).parents[2]))

import argparse
import csv
import logging
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl

from constants import (
    OKABE_ITO,
    STATE_ORDER,
    REPLICATES as REP_ORDER,
    AROM_RES,
    HYDRO_RES,
    RING_ATOMS,
    NEG_ATOMS,
    LYS_POS_ATOMS,
    ARG_POS_ATOMS,
    HIS_POS_ATOMS,
)
from plot_utils import set_pub_style

try:
    import MDAnalysis as mda
    from MDAnalysis.lib.distances import capped_distance, distance_array
    HAS_MDA = True
except Exception:
    mda = None
    capped_distance = None
    distance_array = None
    HAS_MDA = False

try:
    from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis
    HAS_HBA = HAS_MDA
except Exception:
    HAS_HBA = False

try:
    from scipy.special import gammaln
    from scipy.optimize import minimize
    HAS_SCIPY = True
except Exception:
    HAS_SCIPY = False


# ------------------------- config -------------------------

CONDITION_ORDER = ["nhq"]
CONDSTATE_RE = re.compile(r"^(?P<cond>[A-Za-z0-9]+)_(?P<state>closed)$", re.IGNORECASE)

ROLE_TO_SEGID = {
    "IspG_A": "seg_0_system1",
    "FldA":   "seg_1_system2",
    "IspG_B": "seg_2_system1",
}

EXCLUDE_RESNAMES = {"WAT", "SOL", "HOH", "Na+", "NA", "CL", "CL-", "FMN"}

TYPES = ["total", "typed_any", "untyped_contact", "hbond", "polar_contact", "pi_pi", "hydrophobic", "saltbridge"]
TYPE_ORDER = TYPES[:]
CORE_TYPES = ["saltbridge", "hbond", "hydrophobic"]

STATE_COLORS = {"open": OKABE_ITO["sky"], "closed": OKABE_ITO["orange"]}
CONDITION_COLORS = {
    "nhq": OKABE_ITO["bluish_green"],
    "nsq": OKABE_ITO["vermillion"],
    "ox":  OKABE_ITO["reddish_purple"],
}
REP_COLORS = {
    "rep1": OKABE_ITO["blue"],
    "rep2": OKABE_ITO["vermillion"],
    "rep3": OKABE_ITO["bluish_green"],
}

TYPE_COLORS = {
    "saltbridge": OKABE_ITO["reddish_purple"],
    "hbond": OKABE_ITO["blue"],
    "polar_contact": OKABE_ITO["vermillion"],
    "pi_pi": OKABE_ITO["bluish_green"],
    "hydrophobic": OKABE_ITO["orange"],
}
MARKER_MAP = {"open_only": "^", "closed_only": "v", "both": "o", "other": "X"}

FLDA_SEQ = (
    "MAITGIFFGSDTGNTENIAKMIQKQLGKDVADVHDIAKSSKEDLEAYDILLLGIPTWYYGEAQCDWDDFFPTLEEIDFNGKL"
    "VALFGCGDQEDYAEYFCDALGTIRDIIEPRGATIVGHWPTAGYHFEASKGLADDDHFVGLAIDEDRQPELTAERVEKWVKQI"
    "SEELHLDEILNA"
)
ISPG_SEQ = (
    "MHNQAPIQRRKSTRIYVGNVPIGDGAPIAVQSMTNTRTTDVEATVNQIKALERVGADIVRVSVPTMDAAEAFKLIKQQVNVPL"
    "VADIHFDYRIALKVAEYGVDCLRINPGNIGNEERIRMVVDCARDKNIPIRIGVNAGSLEKDLQEKYGEPTPQALLESAMRHVD"
    "HLDRLNFDQFKVSVKASDVFLAVESYRLLAKQIDQPLHLGITEAGGARSGAVKSAIGLGLLLSEGIGDTLRVSLAADPVEEIK"
    "VGFDILKSLRIRSRGINFIACPTCSRQEFDVIGTVNALEQRLEDIITPMDVSIIGCVVNGPGEALVSTLGVTGGNKKSGLYED"
    "GVRKDRLDNNDMIDQLEARIRAKASQLDEARRIDVQQVEK"
)

ISP_A_START, ISP_A_END = 1, 372
FLD_START, FLD_END = 374, 549
ISP_B_START, ISP_B_END = 550, 921
ISP_SEG1_LEN = 372
ISP_TOTAL_LEN = 744
BOUNDARY = ISP_SEG1_LEN + 0.5
FLD_LEN = FLD_END - FLD_START + 1


# ------------------------- logging/style -------------------------

def setup_logging(v: int) -> None:
    level = logging.WARNING if v == 0 else (logging.INFO if v == 1 else logging.DEBUG)
    logging.basicConfig(level=level, format="%(levelname)s: %(message)s")

def base_axes(xlabel: str, ylabel: str, figsize: Tuple[float, float]):
    fig, ax = plt.subplots(figsize=figsize)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", linewidth=0.7, alpha=0.35)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.0)
    ax.spines["bottom"].set_linewidth(1.0)
    ax.tick_params(top=False, right=False)
    return fig, ax

def save_fig(fig, outbase: Path, formats: Sequence[str], dpi: int) -> None:
    outbase.parent.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        fig.savefig(outbase.with_suffix(f".{fmt}"), dpi=dpi)
    plt.close(fig)

def _padded_limits(limits: Tuple[float, float], pad: float) -> Tuple[float, float]:
    return (limits[0] - pad, limits[1] + pad)

def save_type_legend_pdf(
    outbase: Path,
    order: Sequence[str],
    points_by_type: Dict[str, List["Point"]],
) -> None:
    handles, labels = [], []
    for t in order:
        if points_by_type.get(t):
            handles.append(
                plt.Line2D(
                    [0],
                    [0],
                    marker="o",
                    linestyle="None",
                    markerfacecolor=TYPE_COLORS.get(t, "black"),
                    markeredgecolor="black",
                    markersize=6,
                )
            )
            labels.append(t)
    if not handles:
        return
    fig_leg, ax_leg = plt.subplots(figsize=(1.8, 0.35 * len(handles) + 0.35))
    ax_leg.axis("off")
    legend = ax_leg.legend(handles, labels, title="type", frameon=False, loc="center")
    fig_leg.patch.set_alpha(0.0)
    legend.get_frame().set_alpha(0.0)
    outbase.parent.mkdir(parents=True, exist_ok=True)
    fig_leg.savefig(
        outbase.parent / f"{outbase.name}__legend.pdf",
        dpi=300,
        transparent=True,
        bbox_inches="tight",
        pad_inches=0.02,
    )
    plt.close(fig_leg)


# ------------------------- topology / layout -------------------------

@dataclass(frozen=True)
class RoleLayout:
    starts: Dict[str, int]
    role_resids: Dict[str, np.ndarray]
    ispg_concat_resids: np.ndarray
    flda_resids: np.ndarray
    ispg_index: Dict[int, int]
    flda_index: Dict[int, int]
    ispg_A_len: int
    ispg_total_len: int
    flda_len: int
    boundary: float

def _role_residues(u: mda.Universe, role: str):
    seg = ROLE_TO_SEGID[role]
    excl = " and ".join([f"not resname {r}" for r in sorted(EXCLUDE_RESNAMES)])
    sel = f"segid {seg}"
    if excl:
        sel = f"({sel}) and ({excl})"
    return u.select_atoms(sel).residues

def compute_role_layout(u: mda.Universe) -> RoleLayout:
    starts: Dict[str, int] = {}
    role_resids: Dict[str, np.ndarray] = {}
    for role in ROLE_TO_SEGID:
        rg = _role_residues(u, role)
        if len(rg) == 0:
            raise ValueError(f"No residues found for role {role}")
        resids = np.array(sorted(int(r.resid) for r in rg), dtype=int)
        starts[role] = int(resids.min())
        role_resids[role] = resids

    ispg_A = role_resids["IspG_A"]
    ispg_B = role_resids["IspG_B"]
    flda = role_resids["FldA"]
    ispg_concat = np.concatenate([ispg_A, ispg_B])
    ispg_index = {int(r): i for i, r in enumerate(ispg_concat)}
    flda_index = {int(r): i for i, r in enumerate(flda)}

    return RoleLayout(
        starts=starts,
        role_resids=role_resids,
        ispg_concat_resids=ispg_concat,
        flda_resids=flda,
        ispg_index=ispg_index,
        flda_index=flda_index,
        ispg_A_len=len(ispg_A),
        ispg_total_len=len(ispg_concat),
        flda_len=len(flda),
        boundary=len(ispg_A) + 0.5,
    )

def validate_layout_consistency(layout_ref: RoleLayout, u: mda.Universe) -> None:
    layout = compute_role_layout(u)
    for role in ROLE_TO_SEGID:
        if not np.array_equal(layout_ref.role_resids[role], layout.role_resids[role]):
            raise ValueError(f"Residue layout mismatch for role {role}")


# ------------------------- run discovery / units -------------------------

def find_runs(root: Path) -> Dict[str, Dict[str, Dict[str, Dict[str, Path]]]]:
    runs: Dict[str, Dict[str, Dict[str, Dict[str, Path]]]] = {}
    cond = "nhq"
    state = "closed"
    for rep_dir in sorted([p for p in root.iterdir() if p.is_dir()]):
        rep = rep_dir.name
        if rep not in REP_ORDER:
            continue
        top = rep_dir / "npt.tpr"
        if not top.exists():
            top = rep_dir / "topology.pdb"
        if not top.exists():
            continue
        traj = rep_dir / "md_whole_nojump.xtc"
        if not traj.exists():
            cands = sorted(list(rep_dir.glob("md*.xtc")) + list(rep_dir.glob("samples.xtc")))
            if not cands:
                continue
            traj = cands[0]
        runs.setdefault(cond, {}).setdefault(state, {})[rep] = {"top": top, "traj": traj}
    return runs

def infer_time_scale_to_ns(u: mda.Universe) -> float:
    try:
        dt = float(getattr(u.trajectory, "dt", np.nan))
        if np.isfinite(dt) and dt > 10.0:
            return 1.0 / 1000.0
    except Exception:
        pass
    return 1.0

def infer_distance_scale_to_A(u: mda.Universe) -> float:
    ca = u.select_atoms("protein and name CA")
    if len(ca) < 5:
        return 1.0
    d = np.linalg.norm(ca.positions[1:] - ca.positions[:-1], axis=1)
    med = float(np.median(d[np.isfinite(d)]))
    return 10.0 if med < 1.0 else 1.0


# ------------------------- small helpers -------------------------

def _unique_residue_pairs_from_atom_pairs(a_resids: np.ndarray, b_resids: np.ndarray, pairs: np.ndarray) -> np.ndarray:
    if pairs.size == 0:
        return np.empty((0, 2), dtype=int)
    ra = a_resids[pairs[:, 0]].astype(int)
    rb = b_resids[pairs[:, 1]].astype(int)
    rp = np.stack([ra, rb], axis=1)
    view = rp.view([("a", rp.dtype), ("b", rp.dtype)])
    return np.unique(view).view(rp.dtype).reshape(-1, 2)

def _unique_pairs_concat(pairs_list: List[np.ndarray]) -> np.ndarray:
    nonempty = [p for p in pairs_list if isinstance(p, np.ndarray) and p.size > 0]
    if not nonempty:
        return np.empty((0, 2), dtype=int)
    rp = nonempty[0] if len(nonempty) == 1 else np.vstack(nonempty)
    if rp.ndim != 2 or rp.shape[1] != 2:
        rp = rp.reshape((-1, 2))
    view = rp.view([("a", rp.dtype), ("b", rp.dtype)])
    return np.unique(view).view(rp.dtype).reshape(-1, 2)

def _pair_setdiff(left: np.ndarray, right: np.ndarray) -> np.ndarray:
    if left.size == 0:
        return np.empty((0, 2), dtype=int)
    if right.size == 0:
        return left
    right_set = {tuple(map(int, pair)) for pair in right.tolist()}
    kept = [tuple(map(int, pair)) for pair in left.tolist() if tuple(map(int, pair)) not in right_set]
    return np.asarray(kept, dtype=int).reshape(-1, 2) if kept else np.empty((0, 2), dtype=int)

def _ring_centroid_and_normal(coords: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    centroid = coords.mean(axis=0)
    X = coords - centroid
    _, _, vh = np.linalg.svd(X, full_matrices=False)
    normal = vh[-1, :]
    n = np.linalg.norm(normal)
    if n > 0:
        normal = normal / n
    return centroid, normal

def _angle_deg(u: np.ndarray, v: np.ndarray) -> float:
    dot = float(np.clip(np.dot(u, v), -1.0, 1.0))
    return float(np.degrees(np.arccos(dot)))

def _accumulate_occurrence_matrix(mat: np.ndarray, a_index: Dict[int, int], b_index: Dict[int, int], rp: np.ndarray) -> None:
    if rp.size == 0:
        return
    ia = np.fromiter((a_index[int(x)] for x in rp[:, 0]), dtype=int, count=rp.shape[0])
    ib = np.fromiter((b_index[int(x)] for x in rp[:, 1]), dtype=int, count=rp.shape[0])
    np.add.at(mat, (ia, ib), 1)

def sanitize(s: str) -> str:
    s = str(s).strip().replace(" ", "_")
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", s)

def classify_present(open_val: float, closed_val: float, eps: float = 1e-12) -> str:
    o = open_val > eps
    c = closed_val > eps
    if o and (not c):
        return "open_only"
    if c and (not o):
        return "closed_only"
    if o and c:
        return "both"
    return "other"

def occ_value(open_frac: float, closed_frac: float, mode: str) -> float:
    if mode == "max":
        return max(open_frac, closed_frac)
    if mode == "sum":
        return open_frac + closed_frac
    if mode == "open":
        return open_frac
    if mode == "closed":
        return closed_frac
    raise ValueError(mode)


# ------------------------- artifact / pair sanity patch -------------------------

def detect_periodic_image_artifact(
    A_probe,
    B_probe,
    ts,
    direct_far_cutoff_A: float,
    pbc_close_cutoff_A: float,
    d_scale_to_A: float,
) -> Tuple[float, float, bool]:
    d_direct = distance_array(A_probe.positions, B_probe.positions, box=None)
    d_pbc = distance_array(A_probe.positions, B_probe.positions, box=ts.dimensions)
    d_direct_A = float(np.min(d_direct)) * d_scale_to_A
    d_pbc_A = float(np.min(d_pbc)) * d_scale_to_A
    is_artifact = (d_direct_A > direct_far_cutoff_A) and (d_pbc_A < pbc_close_cutoff_A)
    return d_direct_A, d_pbc_A, is_artifact

def filter_atom_pairs_by_direct_distance(
    posA: np.ndarray,
    posB: np.ndarray,
    pairs: np.ndarray,
    direct_limit_native_units: float,
) -> np.ndarray:
    if pairs.size == 0:
        return pairs
    dif = posA[pairs[:, 0]] - posB[pairs[:, 1]]
    d_direct = np.linalg.norm(dif, axis=1)
    keep = d_direct <= direct_limit_native_units
    return pairs[keep]

def filter_centroid_pairs_by_direct_distance(
    centA: np.ndarray,
    centB: np.ndarray,
    pairs: np.ndarray,
    direct_limit_native_units: float,
) -> np.ndarray:
    if pairs.size == 0:
        return pairs
    dif = centA[pairs[:, 0]] - centB[pairs[:, 1]]
    d_direct = np.linalg.norm(dif, axis=1)
    keep = d_direct <= direct_limit_native_units
    return pairs[keep]


# ------------------------- I/O -------------------------

def _atomic_write_timeseries_tsv(path: Path, times: np.ndarray, counts: Dict[str, np.ndarray]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = ["time_ns"] + TYPE_ORDER
    mat = np.column_stack([times] + [counts[t] for t in TYPE_ORDER])
    np.savetxt(path, mat, header="\t".join(cols), fmt=["%.6f"] + ["%d"] * len(TYPE_ORDER))

def save_maps_npz(path: Path, resids_A: np.ndarray, resids_B: np.ndarray, occ_counts: Dict[str, np.ndarray], n_frames: int) -> None:
    payload = {
        "resids_A": resids_A.astype(int),
        "resids_B": resids_B.astype(int),
        "n_frames": np.array([int(n_frames)], dtype=np.int64),
    }
    for k, v in occ_counts.items():
        payload[f"occ_{k}"] = v.astype(np.int32)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **payload)

def load_maps_npz(path: Path) -> Tuple[np.ndarray, np.ndarray, Dict[str, np.ndarray], int]:
    z = np.load(path, allow_pickle=False)
    resids_A = z["resids_A"].astype(int)
    resids_B = z["resids_B"].astype(int)
    n_frames = int(z["n_frames"][0])
    occ_counts = {k: z[f"occ_{k}"].astype(np.int32) for k in TYPE_ORDER}
    return resids_A, resids_B, occ_counts, n_frames

def write_artifact_qc(path: Path, rows: List[Tuple[int, float, float, float, int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["frame", "time_ns", "direct_min_dist_A", "pbc_min_dist_A", "artifact_now"])
        w.writerows(rows)

def write_edge_list_by_type(path: Path, resids_A: np.ndarray, resids_B: np.ndarray, occ_frac_by_type: Dict[str, np.ndarray], min_occ: float) -> None:
    rows = []
    for t in TYPE_ORDER[1:]:
        mat = occ_frac_by_type[t]
        ia, ib = np.where(mat >= min_occ)
        for i, j in zip(ia, ib):
            rows.append((int(resids_A[i]), int(resids_B[j]), t, float(mat[i, j])))
    rows.sort(key=lambda x: (-x[3], x[2], x[0], x[1]))
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["residA", "residB", "interaction_type", "occupancy"])
        for a, b, t, occ in rows:
            w.writerow([a, b, t, f"{occ:.6f}"])

def write_edge_list_wide(path: Path, resids_A: np.ndarray, resids_B: np.ndarray, occ_frac_by_type: Dict[str, np.ndarray], min_occ_any: float) -> None:
    mats = [occ_frac_by_type[t] for t in TYPE_ORDER[1:]]
    maxmat = np.maximum.reduce(mats) if mats else np.zeros_like(occ_frac_by_type["total"])
    ia, ib = np.where(maxmat >= min_occ_any)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["residA", "residB"] + TYPE_ORDER[1:] + ["max_occ"])
        for i, j in zip(ia, ib):
            vals = [float(occ_frac_by_type[t][i, j]) for t in TYPE_ORDER[1:]]
            w.writerow([int(resids_A[i]), int(resids_B[j])] + [f"{v:.6f}" for v in vals] + [f"{max(vals):.6f}"])


# ------------------------- measurement -------------------------

def compute_counts_and_maps(
    u: mda.Universe,
    layout: RoleLayout,
    cutoff_contact: float,
    salt_cutoff: float,
    polar_cutoff: float,
    hydroph_cutoff: float,
    pi_cutoff: float,
    pi_angle_tol: float,
    include_his_salt: bool,
    stride: int,
    t_scale_to_ns: float,
    d_scale_to_A: float,
    use_hbond_analysis: bool,
    hbond_dist: float,
    hbond_angle: float,
    tmin_ns: Optional[float],
    direct_far_cutoff_A: float,
    artifact_pbc_close_cutoff_A: float,
    artifact_min_consecutive: int,
    pair_direct_limit_A: float,
    verbose: bool,
) -> Tuple[np.ndarray, Dict[str, np.ndarray], np.ndarray, np.ndarray, Dict[str, np.ndarray], int, bool, Optional[dict], List[Tuple[int, float, float, float, int]]]:
    seg_ispg_A = ROLE_TO_SEGID["IspG_A"]
    seg_ispg_B = ROLE_TO_SEGID["IspG_B"]
    seg_flda = ROLE_TO_SEGID["FldA"]

    excl = " and ".join([f"not resname {r}" for r in sorted(EXCLUDE_RESNAMES)])
    sel_A = f"(segid {seg_ispg_A} or segid {seg_ispg_B})"
    sel_B = f"(segid {seg_flda})"
    if excl:
        sel_A = f"({sel_A}) and ({excl})"
        sel_B = f"({sel_B}) and ({excl})"

    gA = u.select_atoms(sel_A)
    gB = u.select_atoms(sel_B)
    if gA.n_atoms == 0 or gB.n_atoms == 0:
        raise ValueError("Empty interface selections")

    validate_layout_consistency(layout, u)

    resids_A = layout.ispg_concat_resids.copy()
    resids_B = layout.flda_resids.copy()
    a_index = {rid: i for i, rid in enumerate(resids_A)}
    b_index = {rid: j for j, rid in enumerate(resids_B)}

    occ = {t: np.zeros((resids_A.size, resids_B.size), dtype=np.int32) for t in TYPE_ORDER}

    A_probe = gA.select_atoms("name CA")
    B_probe = gB.select_atoms("name CA")
    if A_probe.n_atoms == 0 or B_probe.n_atoms == 0:
        A_probe = gA.select_atoms("not name H*")
        B_probe = gB.select_atoms("not name H*")

    A_heavy = gA.select_atoms("not name H*")
    B_heavy = gB.select_atoms("not name H*")
    A_heavy_res = A_heavy.resids
    B_heavy_res = B_heavy.resids

    pos_sel_parts = [
        "(resname LYS and name " + " ".join(sorted(LYS_POS_ATOMS)) + ")",
        "(resname ARG and name " + " ".join(sorted(ARG_POS_ATOMS)) + ")",
    ]
    if include_his_salt:
        pos_sel_parts.append("(resname HIS and name " + " ".join(sorted(HIS_POS_ATOMS)) + ")")
    POS_SEL = "(" + " or ".join(pos_sel_parts) + ")"
    NEG_SEL = "(resname ASP GLU and name " + " ".join(sorted(NEG_ATOMS)) + ")"

    A_pos = gA.select_atoms(POS_SEL)
    B_pos = gB.select_atoms(POS_SEL)
    A_neg = gA.select_atoms(NEG_SEL)
    B_neg = gB.select_atoms(NEG_SEL)

    A_pol = gA.select_atoms("not name H* and (name N* or name O* or name S*)")
    B_pol = gB.select_atoms("not name H* and (name N* or name O* or name S*)")
    A_pol_res = A_pol.resids
    B_pol_res = B_pol.resids

    hydro_names = " ".join(sorted(HYDRO_RES))
    A_hyd = gA.select_atoms(f"resname {hydro_names} and not backbone and not name H* and (name C* or name S*)")
    B_hyd = gB.select_atoms(f"resname {hydro_names} and not backbone and not name H* and (name C* or name S*)")
    A_hyd_res = A_hyd.resids
    B_hyd_res = B_hyd.resids

    A_arom_res = [r for r in gA.residues if r.resname.upper() in AROM_RES]
    B_arom_res = [r for r in gB.residues if r.resname.upper() in AROM_RES]

    pair_direct_limit_native = pair_direct_limit_A / d_scale_to_A

    used_hba = False
    hbond_pairs_per_frame: Dict[int, np.ndarray] = {}

    def _accumulate_hbond_pairs(frames: np.ndarray, pairs: np.ndarray) -> None:
        if pairs.size == 0:
            return
        for fr in np.unique(frames):
            m = frames == fr
            rp = pairs[m]
            if rp.size == 0:
                continue
            if int(fr) in hbond_pairs_per_frame:
                hbond_pairs_per_frame[int(fr)] = _unique_pairs_concat([hbond_pairs_per_frame[int(fr)], rp])
            else:
                hbond_pairs_per_frame[int(fr)] = _unique_pairs_concat([rp])

    if use_hbond_analysis and HAS_HBA:
        has_H = u.atoms.select_atoms("name H*").n_atoms > 0
        if has_H:
            hba1 = HydrogenBondAnalysis(
                universe=u,
                donors_sel=sel_A,
                acceptors_sel=sel_B,
                d_a_cutoff=hbond_dist / d_scale_to_A,
                d_h_a_angle_cutoff=hbond_angle,
                update_selections=False,
            )
            hba1.run(step=stride)
            hb1 = hba1.results.hbonds
            if hb1 is not None and len(hb1) > 0:
                fr = hb1[:, 0].astype(int)
                donor_atom_idx = hb1[:, 1].astype(int)
                accept_atom_idx = hb1[:, 3].astype(int)
                donor_resid = u.atoms[donor_atom_idx].resids.astype(int)
                accept_resid = u.atoms[accept_atom_idx].resids.astype(int)
                _accumulate_hbond_pairs(fr, np.stack([donor_resid, accept_resid], axis=1))

            hba2 = HydrogenBondAnalysis(
                universe=u,
                donors_sel=sel_B,
                acceptors_sel=sel_A,
                d_a_cutoff=hbond_dist / d_scale_to_A,
                d_h_a_angle_cutoff=hbond_angle,
                update_selections=False,
            )
            hba2.run(step=stride)
            hb2 = hba2.results.hbonds
            if hb2 is not None and len(hb2) > 0:
                fr = hb2[:, 0].astype(int)
                donor_atom_idx = hb2[:, 1].astype(int)
                accept_atom_idx = hb2[:, 3].astype(int)
                donor_resid_B = u.atoms[donor_atom_idx].resids.astype(int)
                accept_resid_A = u.atoms[accept_atom_idx].resids.astype(int)
                _accumulate_hbond_pairs(fr, np.stack([accept_resid_A, donor_resid_B], axis=1))
            used_hba = True

    times: List[float] = []
    counts: Dict[str, List[int]] = {t: [] for t in TYPE_ORDER}
    n_frames_used = 0
    artifact_run = 0
    artifact_info: Optional[dict] = None
    artifact_qc_rows: List[Tuple[int, float, float, float, int]] = []

    for ts in u.trajectory[::stride]:
        t_ns = float(getattr(ts, "time", ts.frame)) * t_scale_to_ns
        if tmin_ns is not None and t_ns < tmin_ns:
            continue

        d_direct_A, d_pbc_A, artifact_now = detect_periodic_image_artifact(
            A_probe=A_probe,
            B_probe=B_probe,
            ts=ts,
            direct_far_cutoff_A=direct_far_cutoff_A,
            pbc_close_cutoff_A=artifact_pbc_close_cutoff_A,
            d_scale_to_A=d_scale_to_A,
        )
        artifact_qc_rows.append((int(ts.frame), t_ns, d_direct_A, d_pbc_A, int(artifact_now)))

        artifact_run = artifact_run + 1 if artifact_now else 0
        if artifact_run >= artifact_min_consecutive:
            artifact_info = {
                "frame": int(ts.frame),
                "time_ns": float(t_ns),
                "direct_min_dist_A": float(d_direct_A),
                "pbc_min_dist_A": float(d_pbc_A),
            }
            if verbose:
                logging.info("Artifact at frame=%d time=%.3f ns; truncating", ts.frame, t_ns)
            break

        n_frames_used += 1

        pairs_tot = capped_distance(
            A_heavy.positions, B_heavy.positions,
            max_cutoff=cutoff_contact / d_scale_to_A,
            box=ts.dimensions,
            return_distances=False,
        )
        pairs_tot = filter_atom_pairs_by_direct_distance(A_heavy.positions, B_heavy.positions, pairs_tot, pair_direct_limit_native)
        rp_tot = _unique_residue_pairs_from_atom_pairs(A_heavy_res, B_heavy_res, pairs_tot)
        counts["total"].append(int(rp_tot.shape[0]))
        _accumulate_occurrence_matrix(occ["total"], a_index, b_index, rp_tot)

        sb_pairs = []
        if A_pos.n_atoms and B_neg.n_atoms:
            p = capped_distance(A_pos.positions, B_neg.positions, max_cutoff=salt_cutoff / d_scale_to_A, box=ts.dimensions, return_distances=False)
            p = filter_atom_pairs_by_direct_distance(A_pos.positions, B_neg.positions, p, pair_direct_limit_native)
            sb_pairs.append(_unique_residue_pairs_from_atom_pairs(A_pos.resids, B_neg.resids, p))
        if A_neg.n_atoms and B_pos.n_atoms:
            p = capped_distance(A_neg.positions, B_pos.positions, max_cutoff=salt_cutoff / d_scale_to_A, box=ts.dimensions, return_distances=False)
            p = filter_atom_pairs_by_direct_distance(A_neg.positions, B_pos.positions, p, pair_direct_limit_native)
            sb_pairs.append(_unique_residue_pairs_from_atom_pairs(A_neg.resids, B_pos.resids, p))
        rp_sb = _unique_pairs_concat(sb_pairs)
        counts["saltbridge"].append(int(rp_sb.shape[0]))
        _accumulate_occurrence_matrix(occ["saltbridge"], a_index, b_index, rp_sb)

        if used_hba:
            rp_hb = hbond_pairs_per_frame.get(int(ts.frame), np.empty((0, 2), dtype=int))
        else:
            p = capped_distance(A_pol.positions, B_pol.positions, max_cutoff=hbond_dist / d_scale_to_A, box=ts.dimensions, return_distances=False)
            p = filter_atom_pairs_by_direct_distance(A_pol.positions, B_pol.positions, p, pair_direct_limit_native)
            rp_hb = _unique_residue_pairs_from_atom_pairs(A_pol_res, B_pol_res, p)
        counts["hbond"].append(int(rp_hb.shape[0]))
        _accumulate_occurrence_matrix(occ["hbond"], a_index, b_index, rp_hb)

        p = capped_distance(A_pol.positions, B_pol.positions, max_cutoff=polar_cutoff / d_scale_to_A, box=ts.dimensions, return_distances=False)
        p = filter_atom_pairs_by_direct_distance(A_pol.positions, B_pol.positions, p, pair_direct_limit_native)
        rp_pc = _unique_residue_pairs_from_atom_pairs(A_pol_res, B_pol_res, p)
        counts["polar_contact"].append(int(rp_pc.shape[0]))
        _accumulate_occurrence_matrix(occ["polar_contact"], a_index, b_index, rp_pc)

        A_cent, A_norm, A_resid = [], [], []
        for r in A_arom_res:
            names = RING_ATOMS.get(r.resname.upper())
            ag = r.atoms.select_atoms("name " + " ".join(names))
            if ag.n_atoms >= 4:
                c, n = _ring_centroid_and_normal(ag.positions.astype(float))
                A_cent.append(c); A_norm.append(n); A_resid.append(int(r.resid))
        B_cent, B_norm, B_resid = [], [], []
        for r in B_arom_res:
            names = RING_ATOMS.get(r.resname.upper())
            ag = r.atoms.select_atoms("name " + " ".join(names))
            if ag.n_atoms >= 4:
                c, n = _ring_centroid_and_normal(ag.positions.astype(float))
                B_cent.append(c); B_norm.append(n); B_resid.append(int(r.resid))

        rp_pi = np.empty((0, 2), dtype=int)
        if len(A_cent) and len(B_cent):
            A_cent = np.asarray(A_cent, dtype=float)
            B_cent = np.asarray(B_cent, dtype=float)
            p = capped_distance(A_cent, B_cent, max_cutoff=pi_cutoff / d_scale_to_A, box=ts.dimensions, return_distances=False)
            p = filter_centroid_pairs_by_direct_distance(A_cent, B_cent, p, pair_direct_limit_native)
            tmp = []
            for ai, bi in p:
                ang = _angle_deg(A_norm[ai], B_norm[bi])
                if ang <= pi_angle_tol or ang >= (180.0 - pi_angle_tol):
                    tmp.append((A_resid[ai], B_resid[bi]))
            if tmp:
                rp_pi = np.asarray(tmp, dtype=int)
                view = rp_pi.view([("a", rp_pi.dtype), ("b", rp_pi.dtype)])
                rp_pi = np.unique(view).view(rp_pi.dtype).reshape(-1, 2)
        counts["pi_pi"].append(int(rp_pi.shape[0]))
        _accumulate_occurrence_matrix(occ["pi_pi"], a_index, b_index, rp_pi)

        p = capped_distance(A_hyd.positions, B_hyd.positions, max_cutoff=hydroph_cutoff / d_scale_to_A, box=ts.dimensions, return_distances=False)
        p = filter_atom_pairs_by_direct_distance(A_hyd.positions, B_hyd.positions, p, pair_direct_limit_native)
        rp_hy = _unique_residue_pairs_from_atom_pairs(A_hyd_res, B_hyd_res, p)
        counts["hydrophobic"].append(int(rp_hy.shape[0]))
        _accumulate_occurrence_matrix(occ["hydrophobic"], a_index, b_index, rp_hy)

        rp_typed = _unique_pairs_concat([rp_sb, rp_hb, rp_pc, rp_pi, rp_hy])
        counts["typed_any"].append(int(rp_typed.shape[0]))
        _accumulate_occurrence_matrix(occ["typed_any"], a_index, b_index, rp_typed)

        rp_untyped = _pair_setdiff(rp_tot, rp_typed)
        counts["untyped_contact"].append(int(rp_untyped.shape[0]))
        _accumulate_occurrence_matrix(occ["untyped_contact"], a_index, b_index, rp_untyped)

        times.append(t_ns)

    times_arr = np.asarray(times, dtype=float)
    counts_arr = {k: np.asarray(v, dtype=int) for k, v in counts.items()}
    return times_arr, counts_arr, resids_A, resids_B, occ, n_frames_used, used_hba, artifact_info, artifact_qc_rows


# ------------------------- contact count plots / maps -------------------------

def plot_contact_map(outdir: Path, name: str, resids_A: np.ndarray, resids_B: np.ndarray, mat: np.ndarray, title: str) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    im = ax.imshow(mat, aspect="auto", origin="lower", interpolation="nearest")
    fig.colorbar(im, ax=ax, label="Occupancy")
    ax.set_xlabel("FldA resid")
    ax.set_ylabel("IspG resid")
    nA, nB = mat.shape
    xt = np.linspace(0, nB - 1, min(7, nB)).astype(int)
    yt = np.linspace(0, nA - 1, min(7, nA)).astype(int)
    ax.set_xticks(xt, [str(resids_B[i]) for i in xt])
    ax.set_yticks(yt, [str(resids_A[i]) for i in yt])
    ax.set_title(title)
    save_fig(fig, outdir / name, ["pdf", "png"], 300)


# ------------------------- typed interaction maps -------------------------

@dataclass
class Point:
    x: int
    y: int
    occ: float
    present_in: str
    label: str
    t: str

def map_ispg_to_idx(resid: int) -> int:
    if ISP_A_START <= resid <= ISP_A_END:
        return resid
    if ISP_B_START <= resid <= ISP_B_END:
        return ISP_SEG1_LEN + (resid - ISP_B_START + 1)
    raise ValueError(resid)

def map_flda_to_idx(resid: int) -> int:
    if FLD_START <= resid <= FLD_END:
        return resid - FLD_START + 1
    raise ValueError(resid)

def points_by_type_from_open_closed_npz(
    resids_A: np.ndarray,
    resids_B: np.ndarray,
    open_occ_by_type: Dict[str, np.ndarray],
    closed_occ_by_type: Dict[str, np.ndarray],
    occ_mode: str,
    occ_cutoff: float,
) -> Dict[str, List[Point]]:
    out: Dict[str, List[Point]] = {t: [] for t in TYPE_ORDER[1:]}
    for i, residA in enumerate(resids_A):
        for j, residB in enumerate(resids_B):
            for t in TYPE_ORDER[1:]:
                open_val = float(open_occ_by_type[t][i, j])
                closed_val = float(closed_occ_by_type[t][i, j])
                occ = occ_value(open_val, closed_val, occ_mode)
                if occ < occ_cutoff:
                    continue
                out[t].append(Point(
                    x=map_ispg_to_idx(int(residA)),
                    y=map_flda_to_idx(int(residB)),
                    occ=occ,
                    present_in=classify_present(open_val, closed_val),
                    label=f"{int(residA)}-{int(residB)}",
                    t=t,
                ))
    return out

def group_by_present(points: List[Point]) -> Dict[str, List[Point]]:
    grouped = {"open_only": [], "closed_only": [], "both": [], "other": []}
    for p in points:
        grouped[p.present_in if p.present_in in grouped else "other"].append(p)
    return grouped

def scatter_pub_occ_scalar(
    points: List[Point],
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
    figsize: Tuple[float, float],
    xlabel: str,
    ylabel: str,
    xlim: Tuple[float, float],
    ylim: Tuple[float, float],
    cmap_name: str,
    dashed_vline: Optional[float] = None,
    alpha: float = 0.95,
    markersize: float = 6.0,
    edgewidth: float = 0.9,
    axis_pad: float = 0.6,
) -> None:
    if not points:
        return
    fig, ax = base_axes(xlabel, ylabel, figsize)
    vals = [p.occ for p in points]
    vmin, vmax = min(vals), max(vals)
    if vmin == vmax:
        vmin -= 1e-6
        vmax += 1e-6
    cmap = plt.get_cmap(cmap_name)
    norm = mpl.colors.Normalize(vmin=vmin, vmax=vmax)

    grouped = group_by_present(points)
    for key, pts in grouped.items():
        if not pts:
            continue
        ax.scatter(
            [p.x for p in pts],
            [p.y for p in pts],
            s=(markersize * 10.0),
            c=[cmap(norm(p.occ)) for p in pts],
            alpha=alpha,
            marker=MARKER_MAP[key],
            linewidths=edgewidth,
            edgecolors="black",
            clip_on=False,
            zorder=3,
        )
    if dashed_vline is not None:
        ax.axvline(dashed_vline, linestyle="--", linewidth=1.2, color="black", alpha=0.8)
    ax.set_xlim(*_padded_limits(xlim, axis_pad))
    ax.set_ylim(*_padded_limits(ylim, axis_pad))
    sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax, pad=0.02)
    cbar.set_label("Occupancy")
    fig.tight_layout()
    save_fig(fig, outbase, formats, dpi)

def scatter_pub_types_combined(
    points_by_type: Dict[str, List[Point]],
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
    figsize: Tuple[float, float],
    xlabel: str,
    ylabel: str,
    xlim: Tuple[float, float],
    ylim: Tuple[float, float],
    type_order: Optional[Sequence[str]] = None,
    dashed_vline: Optional[float] = None,
    alpha: float = 0.90,
    markersize: float = 6.0,
    edgewidth: float = 0.9,
    axis_pad: float = 0.6,
) -> None:
    total_pts = sum(len(v) for v in points_by_type.values())
    if total_pts == 0:
        return
    order = list(type_order) if type_order is not None else list(TYPE_ORDER[1:])
    fig, ax = base_axes(xlabel, ylabel, figsize)
    for t in order:
        pts_t = points_by_type.get(t, [])
        if not pts_t:
            continue
        color = TYPE_COLORS.get(t, "black")
        for key, pts in group_by_present(pts_t).items():
            if not pts:
                continue
            ax.scatter(
                [p.x for p in pts],
                [p.y for p in pts],
                s=(markersize * 10.0),
                c=color,
                alpha=alpha,
                marker=MARKER_MAP[key],
                linewidths=edgewidth,
                edgecolors="black",
                clip_on=False,
                zorder=3,
            )
    if dashed_vline is not None:
        ax.axvline(dashed_vline, linestyle="--", linewidth=1.2, color="black", alpha=0.8)
    ax.set_xlim(*_padded_limits(xlim, axis_pad))
    ax.set_ylim(*_padded_limits(ylim, axis_pad))
    fig.tight_layout()
    save_fig(fig, outbase, formats, dpi)
    save_type_legend_pdf(outbase, order, points_by_type)


# ------------------------- labeled top tables -------------------------

@dataclass
class TableRow:
    ispg_chain: str
    ispg_pos: int
    ispg_aa: str
    flda_pos: int
    flda_aa: str
    open_frac: float
    closed_frac: float
    occupancy: float
    present_in: str
    pair_label: str
    interaction_type: str
    residA: int
    residB: int

def in_ispg(resid: int) -> bool:
    return (ISP_A_START <= resid <= ISP_A_END) or (ISP_B_START <= resid <= ISP_B_END)

def in_flda(resid: int) -> bool:
    return FLD_START <= resid <= FLD_END

def flda_pos(resid: int) -> int:
    return resid - FLD_START + 1

def ispg_pos_and_chain(resid: int) -> Tuple[str, int]:
    if ISP_A_START <= resid <= ISP_A_END:
        return "A", resid
    if ISP_B_START <= resid <= ISP_B_END:
        return "B", resid - (ISP_B_START - 1)
    return "?", resid

def aa_at(seq: str, pos_1based: int) -> str:
    return seq[pos_1based - 1] if 1 <= pos_1based <= len(seq) else "?"

def build_ranked_rows(
    open_occ_by_type: Dict[str, np.ndarray],
    closed_occ_by_type: Dict[str, np.ndarray],
    resids_A: np.ndarray,
    resids_B: np.ndarray,
    occ_mode: str,
) -> Dict[str, List[TableRow]]:
    out: Dict[str, List[TableRow]] = {t: [] for t in TYPE_ORDER[1:]}
    for t in TYPE_ORDER[1:]:
        for i, residA in enumerate(resids_A):
            for j, residB in enumerate(resids_B):
                open_frac = float(open_occ_by_type[t][i, j])
                closed_frac = float(closed_occ_by_type[t][i, j])
                occ = occ_value(open_frac, closed_frac, occ_mode)
                if occ <= 0.0:
                    continue
                if not (in_ispg(int(residA)) and in_flda(int(residB))):
                    continue
                chain, ipos = ispg_pos_and_chain(int(residA))
                fpos = flda_pos(int(residB))
                out[t].append(TableRow(
                    ispg_chain=chain,
                    ispg_pos=ipos,
                    ispg_aa=aa_at(ISPG_SEQ, ipos),
                    flda_pos=fpos,
                    flda_aa=aa_at(FLDA_SEQ, fpos),
                    open_frac=open_frac,
                    closed_frac=closed_frac,
                    occupancy=occ,
                    present_in=classify_present(open_frac, closed_frac),
                    pair_label=f"{int(residA)}-{int(residB)}",
                    interaction_type=t,
                    residA=int(residA),
                    residB=int(residB),
                ))
        out[t].sort(key=lambda r: (-r.occupancy, r.residA, r.residB))
    return out

def write_ranked_table(path: Path, rows: List[TableRow], topn: int) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["rank", "interaction_type", "pair_label", "residA", "residB", "open_occ", "closed_occ", "plot_occ", "present_in"])
        for rank, r in enumerate(rows[:topn], start=1):
            w.writerow([
                rank, r.interaction_type, r.pair_label, r.residA, r.residB,
                f"{r.open_frac:.6f}", f"{r.closed_frac:.6f}", f"{r.occupancy:.6f}", r.present_in
            ])

def draw_table_panel(rows: List[TableRow], outbase: Path, formats: List[str], dpi: int, figsize: Tuple[float, float]) -> None:
    STATE_COLORS_LOCAL = {"open_only": "#56B4E9", "closed_only": "#E69F00", "both": "#009E73", "other": "#000000"}
    STATE_LABEL = {"open_only": "Open", "closed_only": "Closed", "both": "Both", "other": ""}

    fig, ax = plt.subplots(figsize=figsize, dpi=160)
    ax.set_axis_off()

    _, height_in = figsize
    n = max(1, len(rows))
    top_margin = 0.14
    bottom_margin = 0.08
    usable_height = 1.0 - top_margin - bottom_margin
    header_units = 1.6
    row_h = usable_height / (n + header_units)
    row_h_points = row_h * height_in * 72.0
    body_fs = max(6.2, min(10.0, row_h_points * 0.60))
    header_fs = min(10.5, body_fs * 1.05)

    headers = ["Rank", "Pair", "Open", "Closed", "State"]
    x = [0.00, 0.14, 0.58, 0.75, 0.82]
    x_state_text = x[4] + 0.033
    x_state_dot = x[4] + 0.015
    y = 1.0 - top_margin

    for xi, h in zip(x, headers):
        ax.text(xi, y, h, ha=("right" if h in ["Open", "Closed"] else "left"), va="center", transform=ax.transAxes, fontsize=header_fs, fontweight="bold")
    ax.plot([0.0, 1.0], [y - row_h * 0.55, y - row_h * 0.55], transform=ax.transAxes, color="black", lw=0.9)
    y -= row_h * 1.35

    for i, r in enumerate(rows, start=1):
        pair = f"{r.ispg_aa}{r.ispg_pos}({r.ispg_chain})–{r.flda_aa}{r.flda_pos}"
        state_key = r.present_in if r.present_in in STATE_LABEL else "other"
        cells = [str(i), pair, f"{r.open_frac:.3f}", f"{r.closed_frac:.3f}", STATE_LABEL[state_key]]

        for col_idx, (xi, cell) in enumerate(zip(x, cells)):
            header = headers[col_idx]
            align = "right" if header in ["Open", "Closed"] else "left"
            if header == "State":
                dot_ms = max(3.2, body_fs * 0.55)
                ax.plot([x_state_dot], [y], transform=ax.transAxes, linestyle="None", marker="o", markersize=dot_ms,
                        markerfacecolor=STATE_COLORS_LOCAL[state_key], markeredgecolor="black", markeredgewidth=0.8, zorder=3)
                ax.text(x_state_text, y, cell, ha="left", va="center", transform=ax.transAxes, fontsize=body_fs)
            else:
                ax.text(xi, y, cell, ha=align, va="center", transform=ax.transAxes, fontsize=body_fs)
        y -= row_h

    ax.plot([0.0, 1.0], [max(bottom_margin, y + row_h * 0.55), max(bottom_margin, y + row_h * 0.55)],
            transform=ax.transAxes, color="black", lw=0.8, alpha=0.9)
    save_fig(fig, outbase, formats, dpi)


# ------------------------- ZINB plots -------------------------

def read_type_tsv(path: Path) -> Dict[str, np.ndarray]:
    header = None
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                header = line[1:].strip()
                break
    arr = np.loadtxt(path, comments="#")
    if arr.ndim == 1:
        arr = arr[None, :]
    out: Dict[str, np.ndarray] = {}
    if header:
        cols = header.split()
        col_to_idx = {c: i for i, c in enumerate(cols)}
        for t in TYPE_ORDER:
            out[t] = arr[:, col_to_idx[t]].astype(int) if t in col_to_idx else np.zeros(arr.shape[0], dtype=int)
    else:
        for t in TYPE_ORDER:
            out[t] = np.zeros(arr.shape[0], dtype=int)
    return out

def load_runs_for_zinb(base: Path, conditions: List[str], states: List[str], reps: List[str], types: List[str]):
    data = {s: {t: {c: {} for c in conditions} for t in types} for s in states}
    for cond in conditions:
        for state in states:
            for rep in reps:
                p = base / f"{cond}_{state}" / rep / "interface_contacts_by_type_timeseries.tsv"
                if not p.exists():
                    continue
                d = read_type_tsv(p)
                for t in types:
                    data[state][t][cond][rep] = d[t]
    return data

def empirical_pmf(x: np.ndarray, xs: np.ndarray) -> np.ndarray:
    if x.size == 0:
        return np.zeros_like(xs, dtype=float)
    counts = np.bincount(x.astype(int), minlength=int(xs.max()) + 1)
    pmf = counts.astype(float) / float(x.size)
    return pmf[xs]

def fit_zinb_moment(x: np.ndarray) -> Tuple[float, float, float]:
    x = x.astype(float)
    if x.size == 0:
        return 0.0, 1e-12, 1.0
    p0 = float(np.mean(x == 0))
    x_pos = x[x > 0]
    if x_pos.size < 5:
        mu = float(np.mean(x_pos)) if x_pos.size > 0 else 1e-12
        return p0, max(mu, 1e-12), 1e9
    mu = float(np.mean(x_pos))
    var = float(np.var(x_pos, ddof=0))
    var = max(var, mu + 1e-9)
    k = max((mu * mu) / max(var - mu, 1e-12), 1e-6)
    p = k / (k + mu)
    p0_nb = p ** k
    pi = (p0 - p0_nb) / (1.0 - p0_nb) if p0_nb < 0.999999 else 0.0
    pi = float(np.clip(pi, 0.0, 0.999999))
    return pi, mu, k

def nb_pmf(mu: float, k: float, xs: np.ndarray) -> np.ndarray:
    xs = xs.astype(float)
    p = k / (k + mu)
    if HAS_SCIPY:
        logpmf = gammaln(xs + k) - gammaln(k) - gammaln(xs + 1) + xs * np.log(1.0 - p) + k * np.log(p)
        return np.exp(logpmf)
    out = np.zeros_like(xs, dtype=float)
    for i, x in enumerate(xs.astype(int)):
        logc = math.lgamma(x + k) - math.lgamma(k) - math.lgamma(x + 1)
        out[i] = math.exp(logc) * ((1.0 - p) ** x) * (p ** k)
    return out

def zinb_pmf(pi: float, mu: float, k: float, xs: np.ndarray) -> np.ndarray:
    pmf_nb = nb_pmf(mu, k, xs)
    pmf = (1.0 - pi) * pmf_nb
    pmf = pmf.astype(float)
    pmf[0] = pi + (1.0 - pi) * pmf_nb[0]
    s = pmf.sum()
    if s > 0:
        pmf /= s
    return pmf

def _color(label: str, color_mode: str) -> str:
    if color_mode == "condition":
        return CONDITION_COLORS.get(label, OKABE_ITO["black"])
    if color_mode == "state":
        return STATE_COLORS.get(label, OKABE_ITO["black"])
    if color_mode == "rep":
        return REP_COLORS.get(label, OKABE_ITO["black"])
    return OKABE_ITO["black"]

def pool_concat(rep_series: Dict[str, np.ndarray], reps: Sequence[str]) -> np.ndarray:
    arrs = [rep_series[rep] for rep in reps if rep in rep_series and rep_series[rep].size > 0]
    return np.concatenate(arrs) if arrs else np.array([], dtype=int)

def mean_empirical_pmf(rep_series: Dict[str, np.ndarray], reps: Sequence[str], xs: np.ndarray) -> np.ndarray:
    pmfs = [empirical_pmf(rep_series[rep], xs) for rep in reps if rep in rep_series and rep_series[rep].size > 0]
    return np.mean(np.vstack(pmfs), axis=0) if pmfs else np.zeros_like(xs, dtype=float)

def plot_zinb_layout(
    outdir: Path,
    data,
    labels: List[str],
    reps: Sequence[str],
    types: List[str],
    *,
    color_mode: str,
    pool_mode: str,
    overlay_empirical: bool,
    state: Optional[str] = None,
    condition: Optional[str] = None,
    xmax: int,
    ymax: float,
    figsize: Tuple[float, float],
    no_legend: bool = False,
    xmin: int = 0,
    ymin: float = 0.0,
) -> None:
    xs = np.arange(xmin, xmax + 1)
    outdir.mkdir(parents=True, exist_ok=True)

    def get_rep_series(label: str, type_name: str) -> Dict[str, np.ndarray]:
        if color_mode == "condition":
            return data[state][type_name].get(label, {})
        return data[label][type_name].get(condition, {})

    def plot_one(ax, t: str) -> None:
        for lab in labels:
            rep_series = get_rep_series(lab, t)
            series = pool_concat(rep_series, reps)
            if series.size == 0:
                continue
            pi, mu, k = fit_zinb_moment(series)
            ax.plot(xs, zinb_pmf(pi, mu, k, xs), color=_color(lab, color_mode), label=(f"{condition} {lab}" if color_mode == "state" and condition else lab))
            if overlay_empirical:
                if pool_mode == "meanpmf":
                    pmf_emp = mean_empirical_pmf(rep_series, reps, xs)
                else:
                    pmf_emp = empirical_pmf(series, xs)
                ax.step(xs, pmf_emp, where="mid", color=_color(lab, color_mode), alpha=0.35, linewidth=1.0)
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(ymin, ymax)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", linewidth=0.4, alpha=0.3)
        ax.text(0.98, 0.80, t, transform=ax.transAxes, ha="right", va="top", fontsize=7, fontweight="bold")

    if len(types) == 1:
        fig, ax = plt.subplots(figsize=figsize)
        plot_one(ax, types[0])
        ax.set_xlabel(r"$N$ (contacts)")
        ax.set_ylabel("Probability")
        if not no_legend:
            h, l = ax.get_legend_handles_labels()
            if h:
                ax.legend(frameon=False, loc="upper right")
        fig.savefig(outdir / "zinb.pdf")
        fig.savefig(outdir / "zinb.png", dpi=300)
        plt.close(fig)
        return

    fig, axes = plt.subplots(nrows=len(types), ncols=1, sharex=True, sharey=True, figsize=figsize)
    if len(types) == 1:
        axes = [axes]
    for i, t in enumerate(types):
        plot_one(axes[i], t)
    axes[-1].set_xlabel(r"$N$ (contacts)")
    axes[len(types) // 2].set_ylabel("Probability")
    if not no_legend:
        h, l = axes[0].get_legend_handles_labels()
        if h:
            fig.legend(h, l, loc="upper center", ncol=min(len(l), 4), frameon=False, bbox_to_anchor=(0.5, 1.02))
            plt.tight_layout(rect=[0, 0, 1, 0.93])
        else:
            plt.tight_layout()
    else:
        plt.tight_layout()
    fig.savefig(outdir / "zinb.pdf")
    fig.savefig(outdir / "zinb.png", dpi=300)
    plt.close(fig)


# ------------------------- main pipeline -------------------------

def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Measure interface contacts and write reusable artifacts only.")
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--tmin-ns", type=float, default=None)

    ap.add_argument("--cutoff-contact", type=float, default=4.5, help="Heavy-atom distance cutoff for total contact counting (A).")
    ap.add_argument("--salt-cutoff", type=float, default=4.0, help="Salt-bridge distance cutoff (A).")
    ap.add_argument("--polar-cutoff", type=float, default=3.5, help="Polar-contact distance cutoff (A).")
    ap.add_argument("--hydroph-cutoff", type=float, default=4.5, help="Hydrophobic-contact distance cutoff (A).")
    ap.add_argument("--unify-typed-cutoff", type=float, default=None, help="Optional shared cutoff (A) applied to salt, polar, and hydrophobic contacts for comparison runs.")
    ap.add_argument("--pi-cutoff", type=float, default=5.5)
    ap.add_argument("--pi-angle-tol", type=float, default=30.0)
    ap.add_argument("--include-his-salt", action="store_true")

    ap.add_argument("--use-hbond-analysis", action="store_true")
    ap.add_argument("--hbond-dist", type=float, default=3.5)
    ap.add_argument("--hbond-angle", type=float, default=150.0)

    ap.add_argument("--artifact-direct-far-cutoff", type=float, default=20.0)
    ap.add_argument("--artifact-pbc-close-cutoff", type=float, default=6.0)
    ap.add_argument("--artifact-min-consecutive", type=int, default=1)
    ap.add_argument("--pair-direct-limit", type=float, default=18.0)

    ap.add_argument("--min-occ", type=float, default=0.01)
    ap.add_argument("--min-occ-any", type=float, default=0.01)

    ap.add_argument("-v", "--verbose", action="count", default=0)
    return ap.parse_args()

def main() -> None:
    args = parse_args()
    if not HAS_MDA:
        raise RuntimeError("MDAnalysis is required for measurement")
    setup_logging(args.verbose)
    set_pub_style()
    args.out.mkdir(parents=True, exist_ok=True)

    salt_cutoff = args.unify_typed_cutoff if args.unify_typed_cutoff is not None else args.salt_cutoff
    polar_cutoff = args.unify_typed_cutoff if args.unify_typed_cutoff is not None else args.polar_cutoff
    hydroph_cutoff = args.unify_typed_cutoff if args.unify_typed_cutoff is not None else args.hydroph_cutoff

    runs = find_runs(args.root)
    if not runs:
        raise RuntimeError(f"No runs found under {args.root}")

    any_cond = next(iter(runs))
    any_state = next(iter(runs[any_cond]))
    any_rep = next(iter(runs[any_cond][any_state]))
    u0 = mda.Universe(str(runs[any_cond][any_state][any_rep]["top"]), str(runs[any_cond][any_state][any_rep]["traj"]))
    layout = compute_role_layout(u0)
    t_scale = infer_time_scale_to_ns(u0)
    d_scale = infer_distance_scale_to_A(u0)

    pooled_by_condstate: Dict[Tuple[str, str], Dict[str, np.ndarray]] = {}
    pooled_frames: Dict[Tuple[str, str], int] = {}

    print("Processing trajectories and generating reusable measurement artifacts...")
    for cond in CONDITION_ORDER:
        if cond not in runs:
            continue
        for state in STATE_ORDER:
            if state not in runs[cond]:
                continue

            key_cs = (cond, state)
            pooled_by_condstate[key_cs] = {k: np.zeros((layout.ispg_total_len, layout.flda_len), dtype=np.int64) for k in TYPE_ORDER}
            pooled_frames[key_cs] = 0

            for rep in REP_ORDER:
                if rep not in runs[cond][state]:
                    continue
                top = runs[cond][state][rep]["top"]
                traj = runs[cond][state][rep]["traj"]
                logging.warning("[%s_%s %s] %s | %s", cond, state, rep, top.name, traj.name)

                u = mda.Universe(str(top), str(traj))
                times, counts, resA, resB, occ_counts, n_frames, used_hba, artifact_info, artifact_qc = compute_counts_and_maps(
                    u=u,
                    layout=layout,
                    cutoff_contact=args.cutoff_contact,
                    salt_cutoff=salt_cutoff,
                    polar_cutoff=polar_cutoff,
                    hydroph_cutoff=hydroph_cutoff,
                    pi_cutoff=args.pi_cutoff,
                    pi_angle_tol=args.pi_angle_tol,
                    include_his_salt=args.include_his_salt,
                    stride=args.stride,
                    t_scale_to_ns=t_scale,
                    d_scale_to_A=d_scale,
                    use_hbond_analysis=args.use_hbond_analysis,
                    hbond_dist=args.hbond_dist,
                    hbond_angle=args.hbond_angle,
                    tmin_ns=args.tmin_ns,
                    direct_far_cutoff_A=args.artifact_direct_far_cutoff,
                    artifact_pbc_close_cutoff_A=args.artifact_pbc_close_cutoff,
                    artifact_min_consecutive=args.artifact_min_consecutive,
                    pair_direct_limit_A=args.pair_direct_limit,
                    verbose=(args.verbose >= 2),
                )

                rep_out = args.out / f"{cond}_{state}" / rep
                _atomic_write_timeseries_tsv(rep_out / "interface_contacts_by_type_timeseries.tsv", times, counts)
                save_maps_npz(rep_out / "interaction_maps_counts.npz", resA, resB, occ_counts, n_frames)
                write_artifact_qc(rep_out / "artifact_detection_qc.tsv", artifact_qc)

                occ_frac = {k: occ_counts[k].astype(float) / max(int(n_frames), 1) for k in TYPE_ORDER}
                write_edge_list_by_type(rep_out / "edge_list_by_type.tsv", resA, resB, occ_frac, min_occ=args.min_occ)
                write_edge_list_wide(rep_out / "edge_list_wide.tsv", resA, resB, occ_frac, min_occ_any=args.min_occ_any)

                maps_out = rep_out / "interaction_maps"
                for k in TYPE_ORDER:
                    plot_contact_map(maps_out, f"map_{k}", resA, resB, occ_frac[k], f"{cond}_{state}/{rep}: {k}")

                pooled_frames[key_cs] += int(n_frames)
                for k in TYPE_ORDER:
                    pooled_by_condstate[key_cs][k] += occ_counts[k].astype(np.int64)

                if artifact_info is not None:
                    logging.warning("  artifact frame=%d time=%.3f direct=%.2fA pbc=%.2fA",
                                    artifact_info["frame"], artifact_info["time_ns"],
                                    artifact_info["direct_min_dist_A"], artifact_info["pbc_min_dist_A"])

            # pooled outputs per condition/state
            if pooled_frames[key_cs] > 0:
                condstate_out = args.out / f"{cond}_{state}" / "_POOLED"
                pooled_occ_counts = {k: pooled_by_condstate[key_cs][k].astype(np.int64) for k in TYPE_ORDER}
                pooled_occ_frac = {k: pooled_occ_counts[k].astype(float) / float(pooled_frames[key_cs]) for k in TYPE_ORDER}

                save_maps_npz(condstate_out / "interaction_maps_counts.npz", layout.ispg_concat_resids, layout.flda_resids,
                            {k: pooled_occ_counts[k].astype(np.int32) for k in TYPE_ORDER}, pooled_frames[key_cs])

                write_edge_list_by_type(condstate_out / "edge_list_by_type.tsv", layout.ispg_concat_resids, layout.flda_resids, pooled_occ_frac, min_occ=args.min_occ)
                write_edge_list_wide(condstate_out / "edge_list_wide.tsv", layout.ispg_concat_resids, layout.flda_resids, pooled_occ_frac, min_occ_any=args.min_occ_any)

                maps_out = condstate_out / "interaction_maps"
                for k in TYPE_ORDER:
                    plot_contact_map(maps_out, f"map_{k}", layout.ispg_concat_resids, layout.flda_resids, pooled_occ_frac[k], f"{cond}_{state} pooled: {k}")


    logging.warning("Done. Measurement artifacts written to: %s", args.out.resolve())


if __name__ == "__main__":
    main()
