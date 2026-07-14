#!/usr/bin/env python3
"""
Measure FeS-site bond lengths and RMSD for the FEO and FER validation runs.

Outputs:
- per-frame bond-length CSV
- per-frame RMSD CSV
- summary CSVs
- publication-style plots

The script expects GROMACS-style coordinate units (nm, ps) and converts them to
angstrom and ns for reporting.

Example (see run_fes_parameter_pipeline.sh for the invocation actually used):
  python fes_parameter_pipeline.py

  python fes_parameter_pipeline.py \\
    --run FEO=Parameter generation/Testing_FeS_parameters/FEO \\
    --run FER=Parameter generation/Testing_FeS_parameters/FER \\
    --outdir Parameter generation/Testing_FeS_parameters/fes_parameter_analysis \\
    --cluster-reference-dir Parameter generation/Testing_FeS_parameters/references \\
    --stride 10
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import permutations
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Patch
import numpy as np

try:
    import MDAnalysis as mda
except ImportError:  # pragma: no cover - handled at runtime
    mda = None


OKABE_ITO = {
    "black":          "#000000",
    "orange":         "#E69F00",
    "sky":            "#56B4E9",
    "bluish_green":   "#009E73",
    "yellow":         "#F0E442",
    "blue":           "#0072B2",
    "vermillion":     "#D55E00",
    "reddish_purple": "#CC79A7",
}


def set_pub_style(font_size: float = 8.0, line_width: float = 0.8, tick_size: float = 3.5) -> None:
    """Apply a minimal, publication-ready matplotlib rcParams style."""
    plt.rcParams.update({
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


PS_TO_NS = 1.0 / 1000.0

DEFAULT_STATE_ORDER = ["FEO", "FER"]
RESIDUE_ORDER = ["CM1", "CM2", "CM3"]
STATE_ORDER = list(DEFAULT_STATE_ORDER)
DEFAULT_CLUSTER_REFERENCE_KEYS = ("2y0f", "4g9p")
DEFAULT_CLUSTER_REFERENCE_CANDIDATES = {
    "2y0f": ("2y0f_onechain.pdb", "2y0f.pdb"),
    "4g9p": ("4g9p_onechain.pdb", "4g9p.pdb"),
}

STATE_COLORS = {
    "S1_UB3LYP": OKABE_ITO["blue"],
    "S2_UB3LYP": OKABE_ITO["vermillion"],
    "Tendwa_oneplus": OKABE_ITO["blue"],
    "Tendwa_twoplus": OKABE_ITO["vermillion"],
    "FEO": OKABE_ITO["blue"],
    "FER": OKABE_ITO["vermillion"],
}

RESIDUE_COLORS = {
    "CM1": OKABE_ITO["blue"],
    "CM2": OKABE_ITO["vermillion"],
    "CM3": OKABE_ITO["bluish_green"],
    "C1O": OKABE_ITO["blue"],
    "C2O": OKABE_ITO["vermillion"],
    "C3O": OKABE_ITO["bluish_green"],
    "C1R": OKABE_ITO["blue"],
    "C2R": OKABE_ITO["vermillion"],
    "C3R": OKABE_ITO["bluish_green"],
    "CYM1": OKABE_ITO["blue"],
    "CYM2": OKABE_ITO["vermillion"],
    "CYM3": OKABE_ITO["bluish_green"],
}

SITE_LINESTYLES = {
    "site1": "-",
    "site2": "--",
    "site3": ":",
    "site4": "-.",
}

PANEL_BG = "#FFFFFF"
GRID_COLOR = "#D9D9CC"
SPINE_COLOR = "#222222"
MEDIAN_COLOR = "#111111"
FIG_WIDTH_SCALE = 0.78

PAIR_TYPE_COLORS = {
    "edge_like": OKABE_ITO["blue"],
    "opposite_like": OKABE_ITO["orange"],
    "bonded_like": OKABE_ITO["bluish_green"],
    "nonbonded_like": OKABE_ITO["reddish_purple"],
}

STATE_COLOR_CYCLE = [
    OKABE_ITO["blue"],
    OKABE_ITO["vermillion"],
    OKABE_ITO["bluish_green"],
    OKABE_ITO["orange"],
    OKABE_ITO["reddish_purple"],
    OKABE_ITO["sky"],
]

GREY_STATE_COLORS = {
    "S1_UB3LYP": "#6E6E6E",
    "S2_UB3LYP": "#B3B3B3",
    "Tendwa_oneplus": "#6E6E6E",
    "Tendwa_twoplus": "#B3B3B3",
    "FEO": "#6E6E6E",
    "FER": "#B3B3B3",
}

STATE_DISPLAY_LABELS = {
    "S1_UB3LYP": r"$[4\mathrm{Fe}\!-\!4\mathrm{S}]^{2+}$",
    "S2_UB3LYP": r"$[4\mathrm{Fe}\!-\!4\mathrm{S}]^{1+}$",
    "Tendwa_twoplus": r"$[4\mathrm{Fe}\!-\!4\mathrm{S}]^{2+}$",
    "Tendwa_oneplus": r"$[4\mathrm{Fe}\!-\!4\mathrm{S}]^{1+}$",
    "FEO": r"$[4\mathrm{Fe}\!-\!4\mathrm{S}]^{2+}$",
    "FER": r"$[4\mathrm{Fe}\!-\!4\mathrm{S}]^{1+}$",
}


@dataclass(frozen=True)
class BondDefinition:
    state: str
    site_label: str
    cluster_resindex: int
    cluster_resid: int
    cluster_atom_indices: tuple[int, ...]
    residue_label: str
    residue_name: str
    residue_resindex: int
    residue_resid: int
    sg_atom_index: int
    reference_fe_name: str

    @property
    def bond_label(self) -> str:
        return f"{self.site_label}_{self.residue_label}"


@dataclass(frozen=True)
class RunSpec:
    state: str
    gro: Path
    xtc: Path


@dataclass(frozen=True)
class ClusterGeometryDefinition:
    state: str
    site_label: str
    cluster_resindex: int
    cluster_resid: int
    fe_atom_indices: tuple[int, ...]
    fe_atom_names: tuple[str, ...]
    sulf_atom_indices: tuple[int, ...]
    sulf_atom_names: tuple[str, ...]
    fe_fe_pair_types: tuple[str, ...]
    fe_s_pair_types: tuple[str, ...]


@dataclass(frozen=True)
class ReferenceClusterDefinition:
    reference_name: str
    reference_site_id: str
    atom_labels: tuple[str, ...]
    coords: np.ndarray


def require_mdanalysis() -> None:
    if mda is None:
        raise SystemExit(
            "MDAnalysis is required for this pipeline. "
            "Activate your MD-analysis environment and rerun the script."
        )


def setup_logging(verbose: int) -> None:
    level = logging.WARNING if verbose == 0 else (logging.INFO if verbose == 1 else logging.DEBUG)
    logging.basicConfig(level=level, format="%(levelname)s: %(message)s")


def base_axes(ax, xlabel: str, ylabel: str) -> None:
    ax.figure.patch.set_facecolor("white")
    ax.set_facecolor(PANEL_BG)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", which="major", linewidth=0.75, alpha=0.55, color=GRID_COLOR)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(SPINE_COLOR)
    ax.spines["bottom"].set_color(SPINE_COLOR)
    ax.tick_params(top=False, right=False)


def save_figure(fig, outbase: Path, formats: Sequence[str], dpi: int) -> None:
    outbase.parent.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        fig.savefig(outbase.with_suffix(f".{fmt}"), dpi=dpi)
    plt.close(fig)


def scaled_figsize(width: float, height: float) -> tuple[float, float]:
    return (width * FIG_WIDTH_SCALE, height)


def time_tick_step(max_time_ns: float) -> float:
    if max_time_ns <= 120:
        return 20.0
    if max_time_ns <= 300:
        return 50.0
    if max_time_ns <= 600:
        return 100.0
    return 200.0


def apply_time_axis(ax, times_ns: Sequence[float]) -> None:
    times = np.asarray(times_ns, dtype=float)
    times = times[np.isfinite(times)]
    if times.size == 0:
        return
    tmin = float(times.min())
    tmax = float(times.max())
    step = time_tick_step(tmax)
    xmin = 0.0 if tmin >= 0.0 and tmin <= step else step * np.floor(tmin / step)
    xmax = step * np.ceil(tmax / step)
    if np.isclose(xmax, xmin):
        xmax = xmin + step
    ax.set_xlim(xmin, xmax)
    ax.set_xticks(np.arange(xmin, xmax + (0.5 * step), step))


def style_boxplot(bp, facecolor: str, *, alpha: float = 0.88) -> None:
    for patch in bp["boxes"]:
        patch.set_facecolor(facecolor)
        patch.set_edgecolor(SPINE_COLOR)
        patch.set_linewidth(0.9)
        patch.set_alpha(alpha)
    for artist in bp["medians"]:
        artist.set_color(MEDIAN_COLOR)
        artist.set_linewidth(1.2)
    for key in ("whiskers", "caps"):
        for artist in bp[key]:
            artist.set_color(SPINE_COLOR)
            artist.set_linewidth(0.85)


def add_mean_line(ax, value: float, color: str) -> None:
    ax.axvline(value, color=color, linestyle="--", linewidth=1.0, alpha=0.85)


def legend_without_duplicate_labels(ax, *, ncol: int = 1, fontsize: float = 8.0, loc: str = "best") -> None:
    handles, labels = ax.get_legend_handles_labels()
    seen = set()
    uniq_handles = []
    uniq_labels = []
    for handle, label in zip(handles, labels):
        if label in seen:
            continue
        seen.add(label)
        uniq_handles.append(handle)
        uniq_labels.append(label)
    if uniq_handles:
        ax.legend(uniq_handles, uniq_labels, frameon=False, ncol=ncol, fontsize=fontsize, loc=loc)


def get_state_color(state: str) -> str:
    color = STATE_COLORS.get(state)
    if color is not None:
        return color
    idx = state_order_key(state)
    return STATE_COLOR_CYCLE[idx % len(STATE_COLOR_CYCLE)]


def get_grey_state_color(state: str) -> str:
    color = GREY_STATE_COLORS.get(state)
    if color is not None:
        return color
    idx = state_order_key(state)
    fallback = ["#6E6E6E", "#A6A6A6", "#C7C7C7", "#8A8A8A"]
    return fallback[idx % len(fallback)]


def format_cysteine_xlabel(residue_resid: int) -> str:
    return rf"$S_{{\mathrm{{Cys\,{int(residue_resid)}}}}}$"


def format_state_label(state: str) -> str:
    return STATE_DISPLAY_LABELS.get(state, str(state))


def state_slug(state: str) -> str:
    return str(state).lower().replace(" ", "_")


def short_charge_label(state: str) -> str:
    mapping = {
        "S1_UB3LYP": "2+",
        "S2_UB3LYP": "1+",
        "Tendwa_twoplus": "2+",
        "Tendwa_oneplus": "1+",
    }
    return mapping.get(state, str(state))


def redox_legend_handles(states: Sequence[str]) -> list[Patch]:
    return [
        Patch(
            facecolor=get_state_color(state),
            edgecolor=SPINE_COLOR,
            alpha=0.82,
            label=format_state_label(state),
        )
        for state in states
    ]


def kabsch_rmsd(coords: np.ndarray, ref_coords: np.ndarray) -> float:
    if coords.shape != ref_coords.shape:
        raise ValueError(f"Shape mismatch for RMSD: {coords.shape} vs {ref_coords.shape}")
    if coords.ndim != 2 or coords.shape[1] != 3:
        raise ValueError(f"Expected (n, 3) coordinates, got {coords.shape}")
    if coords.shape[0] == 0:
        raise ValueError("Cannot compute RMSD on an empty selection")

    mob = np.asarray(coords, dtype=np.float64)
    ref = np.asarray(ref_coords, dtype=np.float64)

    mob_centered = mob - mob.mean(axis=0)
    ref_centered = ref - ref.mean(axis=0)

    cov = mob_centered.T @ ref_centered
    v_mat, _, wt_mat = np.linalg.svd(cov)
    det_sign = np.sign(np.linalg.det(v_mat @ wt_mat))
    corr = np.diag([1.0, 1.0, det_sign])
    rot = v_mat @ corr @ wt_mat

    aligned = mob_centered @ rot
    diff = aligned - ref_centered
    return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))


def cluster_rmsd_with_symmetry(coords: np.ndarray, ref_coords: np.ndarray, cluster_rmsd_mode: str) -> float:
    if cluster_rmsd_mode not in {"sf4", "sf4_sg"}:
        raise ValueError(f"Unsupported cluster RMSD mode: {cluster_rmsd_mode}")

    if coords.shape != ref_coords.shape:
        raise ValueError(f"Shape mismatch for RMSD: {coords.shape} vs {ref_coords.shape}")

    # The cubane labels in different reference structures are not guaranteed to
    # use the same FE1..FE4 / S1..S4 naming convention. We therefore minimize
    # over equivalent Fe and inorganic-S permutations instead of trusting names.
    fe_perms = tuple(permutations(range(4)))
    s_perms = tuple(permutations(range(4)))

    best = np.inf
    trailing = ref_coords[8:]
    for fe_perm in fe_perms:
        for s_perm in s_perms:
            reordered = np.vstack([
                ref_coords[list(fe_perm)],
                ref_coords[[4 + idx for idx in s_perm]],
                trailing,
            ])
            best = min(best, kabsch_rmsd(coords, reordered))
    return float(best)


def find_atom_index(residue, atom_name: str) -> int:
    atoms = residue.atoms.select_atoms(f"name {atom_name}")
    if len(atoms) != 1:
        raise ValueError(
            f"Expected exactly one atom named {atom_name} in residue "
            f"{residue.resname}{residue.resid}, found {len(atoms)}"
        )
    return int(atoms.indices[0])


def sorted_sf4_residues(universe) -> List:
    residues = [res for res in universe.residues if res.resname in ("SF4", "FER", "FEO")]
    residues.sort(key=lambda res: int(np.min(res.atoms.indices)))
    return residues


def sorted_cm_residues(universe, residue_name: str) -> List:
    residues = [res for res in universe.residues if res.resname == residue_name]
    residues.sort(key=lambda res: int(np.min(res.atoms.indices)))
    return residues


_RESIDUE_ORDER_CANDIDATES = [
    ["CM1", "CM2", "CM3"],
    ["C1O", "C2O", "C3O"],
    ["C1R", "C2R", "C3R"],
]


def detect_residue_order(universe) -> List[str]:
    """Return the first residue-naming scheme present in the universe, or []."""
    for candidate in _RESIDUE_ORDER_CANDIDATES:
        if all(sorted_cm_residues(universe, name) for name in candidate):
            return candidate
    return []


def identify_bond_definitions(universe, state: str) -> List[BondDefinition]:
    sf4_residues = sorted_sf4_residues(universe)
    if not sf4_residues:
        raise ValueError(f"No SF4 residues found for {state}")
    definitions: List[BondDefinition] = []

    active_residue_order = detect_residue_order(universe)

    if active_residue_order:
        available_by_name = {name: sorted_cm_residues(universe, name) for name in active_residue_order}
        for name, residues in available_by_name.items():
            if len(residues) < len(sf4_residues):
                raise ValueError(
                    f"Found {len(residues)} residues named {name}, but {len(sf4_residues)} SF4 sites for {state}"
                )

        used_resindices = {name: set() for name in active_residue_order}

        for site_idx, sf4_res in enumerate(sf4_residues, start=1):
            fe_atoms = sf4_res.atoms.select_atoms("name FE*")
            if len(fe_atoms) == 0:
                raise ValueError(f"SF4 residue {sf4_res.resid} in {state} has no FE atoms")
            cluster_center = fe_atoms.positions.mean(axis=0)
            site_label = f"site{site_idx}"

            for residue_name in active_residue_order:
                best_residue = None
                best_distance = None
                for candidate in available_by_name[residue_name]:
                    if candidate.resindex in used_resindices[residue_name]:
                        continue
                    sg_index = find_atom_index(candidate, "SG")
                    sg_position = universe.atoms[sg_index].position
                    distance = float(np.linalg.norm(sg_position - cluster_center))
                    if best_distance is None or distance < best_distance:
                        best_distance = distance
                        best_residue = candidate

                if best_residue is None:
                    raise ValueError(f"Could not assign {residue_name} to {site_label} for {state}")

                sg_atom_index = find_atom_index(best_residue, "SG")
                sg_position = universe.atoms[sg_atom_index].position
                nearest_fe_idx = int(np.argmin(np.linalg.norm(fe_atoms.positions - sg_position, axis=1)))
                reference_fe_name = str(fe_atoms[nearest_fe_idx].name)
                used_resindices[residue_name].add(best_residue.resindex)

                definitions.append(BondDefinition(
                    state=state,
                    site_label=site_label,
                    cluster_resindex=int(sf4_res.resindex),
                    cluster_resid=int(sf4_res.resid),
                    cluster_atom_indices=tuple(int(i) for i in fe_atoms.indices),
                    residue_label=residue_name,
                    residue_name=residue_name,
                    residue_resindex=int(best_residue.resindex),
                    residue_resid=int(best_residue.resid),
                    sg_atom_index=int(sg_atom_index),
                    reference_fe_name=reference_fe_name,
                ))
    else:
        cym_residues = sorted_cm_residues(universe, "CYM")
        if len(cym_residues) < 3 * len(sf4_residues):
            raise ValueError(
                f"Expected at least {3 * len(sf4_residues)} CYM residues for {len(sf4_residues)} SF4 sites in {state}, "
                f"found {len(cym_residues)}"
            )

        used_resindices: set[int] = set()
        for site_idx, sf4_res in enumerate(sf4_residues, start=1):
            fe_atoms = sf4_res.atoms.select_atoms("name FE*")
            if len(fe_atoms) == 0:
                raise ValueError(f"SF4 residue {sf4_res.resid} in {state} has no FE atoms")
            cluster_center = fe_atoms.positions.mean(axis=0)
            site_label = f"site{site_idx}"

            candidates: list[tuple[float, object]] = []
            for candidate in cym_residues:
                if candidate.resindex in used_resindices:
                    continue
                sg_index = find_atom_index(candidate, "SG")
                sg_position = universe.atoms[sg_index].position
                distance = float(np.linalg.norm(sg_position - cluster_center))
                candidates.append((distance, candidate))

            candidates.sort(key=lambda item: item[0])
            selected = [candidate for _, candidate in candidates[:3]]
            if len(selected) != 3:
                raise ValueError(f"Could not assign 3 CYM residues to {site_label} for {state}")

            selected.sort(key=lambda residue: int(residue.resid))
            for coord_idx, best_residue in enumerate(selected, start=1):
                sg_atom_index = find_atom_index(best_residue, "SG")
                sg_position = universe.atoms[sg_atom_index].position
                nearest_fe_idx = int(np.argmin(np.linalg.norm(fe_atoms.positions - sg_position, axis=1)))
                reference_fe_name = str(fe_atoms[nearest_fe_idx].name)
                used_resindices.add(best_residue.resindex)

                definitions.append(BondDefinition(
                    state=state,
                    site_label=site_label,
                    cluster_resindex=int(sf4_res.resindex),
                    cluster_resid=int(sf4_res.resid),
                    cluster_atom_indices=tuple(int(i) for i in fe_atoms.indices),
                    residue_label=f"CYM{coord_idx}",
                    residue_name="CYM",
                    residue_resindex=int(best_residue.resindex),
                    residue_resid=int(best_residue.resid),
                    sg_atom_index=int(sg_atom_index),
                    reference_fe_name=reference_fe_name,
                ))

    definitions.sort(key=lambda item: (item.site_label, item.residue_resid))
    return definitions


def identify_cluster_geometry_definitions(universe, state: str) -> List[ClusterGeometryDefinition]:
    sf4_residues = sorted_sf4_residues(universe)
    geometry_definitions: List[ClusterGeometryDefinition] = []

    for site_idx, sf4_res in enumerate(sf4_residues, start=1):
        fe_atoms = sf4_res.atoms.select_atoms("name FE*")
        sulf_atoms = sf4_res.atoms.select_atoms("name S* and not name SG")
        if len(fe_atoms) != 4:
            raise ValueError(f"Expected 4 Fe atoms in {state} {sf4_res.resname}{sf4_res.resid}, found {len(fe_atoms)}")
        if len(sulf_atoms) != 4:
            raise ValueError(f"Expected 4 inorganic sulfurs in {state} {sf4_res.resname}{sf4_res.resid}, found {len(sulf_atoms)}")

        fe_order = np.argsort(fe_atoms.names.astype(str))
        sulf_order = np.argsort(sulf_atoms.names.astype(str))
        ordered_fe_atoms = fe_atoms[fe_order]
        ordered_sulf_atoms = sulf_atoms[sulf_order]
        fe_names = tuple(str(name) for name in ordered_fe_atoms.names)
        sulf_names = tuple(str(name) for name in ordered_sulf_atoms.names)

        fe_fe_pairs = all_unique_pairs(fe_names)
        fe_s_pairs = all_cross_pairs(fe_names, sulf_names)

        fe_positions = ordered_fe_atoms.positions
        sulf_positions = ordered_sulf_atoms.positions
        fe_fe_reference = [float(np.linalg.norm(fe_positions[i] - fe_positions[j])) for i, j, _ in fe_fe_pairs]
        fe_s_reference = [float(np.linalg.norm(fe_positions[i] - sulf_positions[j])) for i, j, _ in fe_s_pairs]

        fe_fe_pair_types = classify_pair_types_from_reference(
            fe_fe_reference,
            short_label="edge_like",
            long_label="opposite_like",
        )
        fe_s_pair_types = classify_pair_types_from_reference(
            fe_s_reference,
            short_label="bonded_like",
            long_label="nonbonded_like",
            expected_short_count=12,
        )

        geometry_definitions.append(ClusterGeometryDefinition(
            state=state,
            site_label=f"site{site_idx}",
            cluster_resindex=int(sf4_res.resindex),
            cluster_resid=int(sf4_res.resid),
            fe_atom_indices=tuple(int(i) for i in ordered_fe_atoms.indices),
            fe_atom_names=fe_names,
            sulf_atom_indices=tuple(int(i) for i in ordered_sulf_atoms.indices),
            sulf_atom_names=sulf_names,
            fe_fe_pair_types=tuple(fe_fe_pair_types),
            fe_s_pair_types=tuple(fe_s_pair_types),
        ))

    return geometry_definitions


def all_unique_pairs(items: Sequence[str]) -> List[Tuple[int, int, str]]:
    pairs: List[Tuple[int, int, str]] = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            pairs.append((i, j, f"{items[i]}-{items[j]}"))
    return pairs


def all_cross_pairs(a_items: Sequence[str], b_items: Sequence[str]) -> List[Tuple[int, int, str]]:
    pairs: List[Tuple[int, int, str]] = []
    for i in range(len(a_items)):
        for j in range(len(b_items)):
            pairs.append((i, j, f"{a_items[i]}-{b_items[j]}"))
    return pairs


def classify_pair_types_from_reference(
    distances: Sequence[float],
    short_label: str,
    long_label: str,
    expected_short_count: int | None = None,
) -> List[str]:
    values = np.asarray(distances, dtype=float)
    if values.size == 0:
        return []

    order = np.argsort(values)
    sorted_values = values[order]

    if expected_short_count is not None and 0 < expected_short_count < len(values):
        split_idx = expected_short_count
    else:
        diffs = np.diff(sorted_values)
        if diffs.size == 0:
            split_idx = len(values)
        else:
            split_idx = int(np.argmax(diffs) + 1)
            if split_idx <= 0 or split_idx >= len(values):
                split_idx = max(1, len(values) // 2)

    out = np.empty(len(values), dtype=object)
    out[order[:split_idx]] = short_label
    out[order[split_idx:]] = long_label
    return [str(x) for x in out]


def trajectory_time_ns(ts, fallback_dt_ps: float) -> float:
    time_ps = getattr(ts, "time", None)
    if time_ps is None or not np.isfinite(time_ps):
        time_ps = float(ts.frame) * fallback_dt_ps
    return float(time_ps) * PS_TO_NS


def ordered_cluster_site_atoms(
    universe,
    site_label: str,
    geometry_by_site: Dict[str, ClusterGeometryDefinition],
    bond_definitions_by_site: Dict[str, list[BondDefinition]],
    cluster_rmsd_mode: str,
) -> tuple[tuple[str, ...], list[int], np.ndarray]:
    geometry = geometry_by_site[site_label]
    atom_labels = list(geometry.fe_atom_names) + list(geometry.sulf_atom_names)
    atom_indices = list(geometry.fe_atom_indices) + list(geometry.sulf_atom_indices)

    if cluster_rmsd_mode == "sf4_sg":
        ordered_bonds = sorted(
            bond_definitions_by_site[site_label],
            key=lambda definition: (
                definition.reference_fe_name,
                int(definition.residue_resid),
                definition.residue_label,
            ),
        )
        atom_labels.extend(f"SG_{definition.reference_fe_name}_{definition.residue_label}" for definition in ordered_bonds)
        atom_indices.extend(int(definition.sg_atom_index) for definition in ordered_bonds)
    elif cluster_rmsd_mode != "sf4":
        raise ValueError(f"Unsupported cluster RMSD mode: {cluster_rmsd_mode}")

    return tuple(atom_labels), atom_indices, universe.atoms[atom_indices].positions.copy()


def load_reference_cluster_definitions(
    reference_dirs: Sequence[Path],
    cluster_rmsd_mode: str,
) -> Dict[str, list[ReferenceClusterDefinition]]:
    references: Dict[str, list[ReferenceClusterDefinition]] = {}

    for ref_key in DEFAULT_CLUSTER_REFERENCE_KEYS:
        ref_path = None
        for ref_dir in reference_dirs:
            for candidate_name in DEFAULT_CLUSTER_REFERENCE_CANDIDATES[ref_key]:
                candidate_path = ref_dir / candidate_name
                if candidate_path.exists():
                    ref_path = candidate_path
                    break
            if ref_path is not None:
                break
        if ref_path is None:
            searched = ", ".join(str(ref_dir) for ref_dir in reference_dirs)
            wanted = ", ".join(DEFAULT_CLUSTER_REFERENCE_CANDIDATES[ref_key])
            raise FileNotFoundError(f"Missing reference structure for {ref_key}; looked for {wanted} in {searched}")

        ref_universe = mda.Universe(str(ref_path))
        ref_sites: list[ReferenceClusterDefinition] = []

        for sf4_res in sorted_sf4_residues(ref_universe):
            fe_atoms = sf4_res.atoms.select_atoms("name FE*")
            sulf_atoms = sf4_res.atoms.select_atoms("name S* and not name SG")
            if len(fe_atoms) != 4 or len(sulf_atoms) != 4:
                raise ValueError(
                    f"Reference {ref_key} {sf4_res.resname}{sf4_res.resid} does not contain a complete SF4 cluster"
                )

            fe_order = np.argsort(fe_atoms.names.astype(str))
            sulf_order = np.argsort(sulf_atoms.names.astype(str))
            ordered_fe_atoms = fe_atoms[fe_order]
            ordered_sulf_atoms = sulf_atoms[sulf_order]

            atom_labels = [str(name) for name in ordered_fe_atoms.names] + [str(name) for name in ordered_sulf_atoms.names]
            coord_blocks = [ordered_fe_atoms.positions.copy(), ordered_sulf_atoms.positions.copy()]

            if cluster_rmsd_mode == "sf4_sg":
                sg_atoms = ref_universe.select_atoms("protein and name SG")
                if len(sg_atoms) < 3:
                    raise ValueError(f"Reference {ref_key} does not contain enough SG atoms for sf4_sg mode")

                min_fe_distances = np.min(
                    np.linalg.norm(sg_atoms.positions[:, None, :] - ordered_fe_atoms.positions[None, :, :], axis=2),
                    axis=1,
                )
                candidate_order = np.argsort(min_fe_distances)[:3]
                sg_entries = []
                for atom in sg_atoms[candidate_order]:
                    nearest_fe_idx = int(np.argmin(np.linalg.norm(ordered_fe_atoms.positions - atom.position, axis=1)))
                    sg_entries.append((str(ordered_fe_atoms.names[nearest_fe_idx]), int(atom.resid), str(atom.segid), atom))
                sg_entries.sort(key=lambda item: (item[0], item[1], item[2]))
                atom_labels.extend(f"SG_{fe_name}_{idx + 1}" for idx, (fe_name, _, _, _) in enumerate(sg_entries))
                coord_blocks.append(np.vstack([atom.position.copy() for _, _, _, atom in sg_entries]))
            elif cluster_rmsd_mode != "sf4":
                raise ValueError(f"Unsupported cluster RMSD mode: {cluster_rmsd_mode}")

            ref_sites.append(
                ReferenceClusterDefinition(
                    reference_name=ref_key,
                    reference_site_id=f"{sf4_res.segid or sf4_res.chainID or '?'}:{sf4_res.resid}",
                    atom_labels=tuple(atom_labels),
                    coords=np.vstack(coord_blocks),
                )
            )

        references[ref_key] = ref_sites

    return references


def assign_reference_clusters(
    site_labels: Sequence[str],
    site_reference_coords: Dict[str, np.ndarray],
    site_atom_labels: Dict[str, tuple[str, ...]],
    reference_clusters: Dict[str, list[ReferenceClusterDefinition]],
) -> Dict[str, Dict[str, ReferenceClusterDefinition]]:
    assignments: Dict[str, Dict[str, ReferenceClusterDefinition]] = {}

    for ref_name, ref_sites in reference_clusters.items():
        if len(ref_sites) == 1:
            only_ref = ref_sites[0]
            for site_label in site_labels:
                if len(site_atom_labels[site_label]) != len(only_ref.atom_labels):
                    raise ValueError(
                        f"Reference {ref_name} atom count does not match {site_label}: "
                        f"{len(only_ref.atom_labels)} vs {len(site_atom_labels[site_label])}"
                    )
            assignments[ref_name] = {site_label: only_ref for site_label in site_labels}
            continue

        candidate_pairs: list[tuple[float, str, int]] = []
        for site_label in site_labels:
            for ref_idx, ref_site in enumerate(ref_sites):
                if len(site_atom_labels[site_label]) != len(ref_site.atom_labels):
                    continue
                candidate_pairs.append((
                    cluster_rmsd_with_symmetry(site_reference_coords[site_label], ref_site.coords, "sf4"),
                    site_label,
                    ref_idx,
                ))

        candidate_pairs.sort(key=lambda item: item[0])
        selected_sites: set[str] = set()
        selected_refs: set[int] = set()
        ref_mapping: Dict[str, ReferenceClusterDefinition] = {}

        for _, site_label, ref_idx in candidate_pairs:
            if site_label in selected_sites or ref_idx in selected_refs:
                continue
            ref_mapping[site_label] = ref_sites[ref_idx]
            selected_sites.add(site_label)
            selected_refs.add(ref_idx)

        missing = [site_label for site_label in site_labels if site_label not in ref_mapping]
        if missing:
            raise ValueError(f"Could not assign crystal reference clusters from {ref_name} to sites: {', '.join(missing)}")

        assignments[ref_name] = ref_mapping

    return assignments


def measure_run(
    spec: RunSpec,
    stride: int,
    rmsd_selection: str,
    cluster_rmsd_mode: str,
    cluster_reference_dirs: Sequence[Path],
) -> tuple[list[dict], list[dict], list[dict], list[dict], list[dict], list[dict], list[BondDefinition]]:
    require_mdanalysis()

    logging.warning("Loading %s", spec.state)
    universe = mda.Universe(str(spec.gro), str(spec.xtc))
    bond_definitions = identify_bond_definitions(universe, spec.state)
    geometry_definitions = identify_cluster_geometry_definitions(universe, spec.state)
    geometry_by_site = {geometry.site_label: geometry for geometry in geometry_definitions}
    bond_definitions_by_site: Dict[str, list[BondDefinition]] = defaultdict(list)
    for definition in bond_definitions:
        bond_definitions_by_site[definition.site_label].append(definition)

    rmsd_atoms = universe.select_atoms(rmsd_selection)
    if len(rmsd_atoms) == 0:
        raise ValueError(f"RMSD selection returned no atoms for {spec.state}: {rmsd_selection}")
    reference_rmsd_coords = rmsd_atoms.positions.copy()
    fallback_dt_ps = float(getattr(universe.trajectory, "dt", 1.0) or 1.0)

    cluster_site_labels = sorted(geometry_by_site, key=lambda label: int(label.replace("site", "")))
    cluster_site_indices: Dict[str, list[int]] = {}
    cluster_site_atom_labels: Dict[str, tuple[str, ...]] = {}
    cluster_site_reference_coords: Dict[str, np.ndarray] = {}
    for site_label in cluster_site_labels:
        atom_labels, atom_indices, site_coords = ordered_cluster_site_atoms(
            universe=universe,
            site_label=site_label,
            geometry_by_site=geometry_by_site,
            bond_definitions_by_site=bond_definitions_by_site,
            cluster_rmsd_mode=cluster_rmsd_mode,
        )
        cluster_site_atom_labels[site_label] = atom_labels
        cluster_site_indices[site_label] = atom_indices
        cluster_site_reference_coords[site_label] = site_coords

    crystal_reference_clusters = load_reference_cluster_definitions(cluster_reference_dirs, cluster_rmsd_mode)
    crystal_reference_assignments = assign_reference_clusters(
        site_labels=cluster_site_labels,
        site_reference_coords=cluster_site_reference_coords,
        site_atom_labels=cluster_site_atom_labels,
        reference_clusters=crystal_reference_clusters,
    )
    internal_reference_vectors: Dict[str, np.ndarray] = {}
    fe_fe_pairs_by_site: Dict[str, List[Tuple[int, int, str, str]]] = {}
    fe_s_pairs_by_site: Dict[str, List[Tuple[int, int, str, str]]] = {}

    for geometry in geometry_definitions:
        fe_positions = universe.atoms[list(geometry.fe_atom_indices)].positions.copy()
        sulf_positions = universe.atoms[list(geometry.sulf_atom_indices)].positions.copy()
        fe_fe_pairs = all_unique_pairs(geometry.fe_atom_names)
        fe_s_pairs = all_cross_pairs(geometry.fe_atom_names, geometry.sulf_atom_names)
        fe_fe_pairs_by_site[geometry.site_label] = [
            (i, j, pair_label, pair_type)
            for (i, j, pair_label), pair_type in zip(fe_fe_pairs, geometry.fe_fe_pair_types)
        ]
        fe_s_pairs_by_site[geometry.site_label] = [
            (i, j, pair_label, pair_type)
            for (i, j, pair_label), pair_type in zip(fe_s_pairs, geometry.fe_s_pair_types)
        ]

        fe_fe_distances = [
            float(np.linalg.norm(fe_positions[i] - fe_positions[j]))
            for i, j, _ in fe_fe_pairs
        ]
        fe_s_distances = [
            float(np.linalg.norm(fe_positions[i] - sulf_positions[j]))
            for i, j, _ in fe_s_pairs
        ]
        internal_reference_vectors[geometry.site_label] = np.asarray(fe_fe_distances + fe_s_distances, dtype=np.float64)

    bond_rows: list[dict] = []
    rmsd_rows: list[dict] = []
    cluster_rmsd_rows: list[dict] = []
    internal_distance_rmsd_rows: list[dict] = []
    fe_fe_rows: list[dict] = []
    fe_s_rows: list[dict] = []

    for ts in universe.trajectory[::stride]:
        time_ns = trajectory_time_ns(ts, fallback_dt_ps=fallback_dt_ps)

        rmsd_value_native = kabsch_rmsd(rmsd_atoms.positions, reference_rmsd_coords)
        rmsd_rows.append({
            "state": spec.state,
            "frame": int(ts.frame),
            "time_ns": time_ns,
            "backbone_rmsd_A": rmsd_value_native,
        })

        for site_label, atom_indices in cluster_site_indices.items():
            current_coords = universe.atoms[atom_indices].positions
            for ref_name in DEFAULT_CLUSTER_REFERENCE_KEYS:
                ref_site = crystal_reference_assignments[ref_name][site_label]
                cluster_rmsd_rows.append({
                    "state": spec.state,
                    "frame": int(ts.frame),
                    "time_ns": time_ns,
                    "site_label": site_label,
                    "cluster_rmsd_mode": cluster_rmsd_mode,
                    "cluster_reference": ref_name,
                    "reference_site_id": ref_site.reference_site_id,
                    "cluster_site_rmsd_A": cluster_rmsd_with_symmetry(current_coords, ref_site.coords, cluster_rmsd_mode),
                })

        for geometry in geometry_definitions:
            fe_positions = universe.atoms[list(geometry.fe_atom_indices)].positions
            sulf_positions = universe.atoms[list(geometry.sulf_atom_indices)].positions

            current_fe_fe: List[float] = []
            for i, j, pair_label, pair_type in fe_fe_pairs_by_site[geometry.site_label]:
                distance_A = float(np.linalg.norm(fe_positions[i] - fe_positions[j]))
                current_fe_fe.append(distance_A)
                fe_fe_rows.append({
                    "state": spec.state,
                    "frame": int(ts.frame),
                    "time_ns": time_ns,
                    "site_label": geometry.site_label,
                    "pair_label": pair_label,
                    "pair_type": pair_type,
                    "distance_A": distance_A,
                })

            current_fe_s: List[float] = []
            for i, j, pair_label, pair_type in fe_s_pairs_by_site[geometry.site_label]:
                distance_A = float(np.linalg.norm(fe_positions[i] - sulf_positions[j]))
                current_fe_s.append(distance_A)
                fe_s_rows.append({
                    "state": spec.state,
                    "frame": int(ts.frame),
                    "time_ns": time_ns,
                    "site_label": geometry.site_label,
                    "pair_label": pair_label,
                    "pair_type": pair_type,
                    "distance_A": distance_A,
                })

            current_internal = np.asarray(current_fe_fe + current_fe_s, dtype=np.float64)
            ref_internal = internal_reference_vectors[geometry.site_label]
            internal_distance_rmsd_rows.append({
                "state": spec.state,
                "frame": int(ts.frame),
                "time_ns": time_ns,
                "site_label": geometry.site_label,
                "internal_distance_rmsd_A": float(np.sqrt(np.mean((current_internal - ref_internal) ** 2))),
            })

        for definition in bond_definitions:
            sg_position = universe.atoms[definition.sg_atom_index].position
            fe_positions = universe.atoms[list(definition.cluster_atom_indices)].positions
            fe_distances = np.linalg.norm(fe_positions - sg_position, axis=1)
            min_idx = int(np.argmin(fe_distances))
            fe_names = universe.atoms[list(definition.cluster_atom_indices)].names

            bond_rows.append({
                "state": spec.state,
                "frame": int(ts.frame),
                "time_ns": time_ns,
                "site_label": definition.site_label,
                "bond_label": definition.bond_label,
                "cluster_resid": definition.cluster_resid,
                "residue_name": definition.residue_name,
                "residue_resid": definition.residue_resid,
                "reference_fe_name": definition.reference_fe_name,
                "current_fe_name": str(fe_names[min_idx]),
                "distance_A": float(fe_distances[min_idx]),
            })

    return bond_rows, rmsd_rows, cluster_rmsd_rows, internal_distance_rmsd_rows, fe_fe_rows, fe_s_rows, bond_definitions


def write_csv(path: Path, rows: Sequence[dict], fieldnames: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def summarize_bonds(bond_rows: Sequence[dict]) -> list[dict]:
    grouped: Dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in bond_rows:
        grouped[(str(row["state"]), str(row["bond_label"]))].append(row)

    summary_rows: list[dict] = []
    for (state, bond_label), rows in sorted(grouped.items()):
        distances = np.array([float(row["distance_A"]) for row in rows], dtype=float)
        current_fe_counts = Counter(str(row["current_fe_name"]) for row in rows)
        first = rows[0]
        summary_rows.append({
            "state": state,
            "bond_label": bond_label,
            "site_label": first["site_label"],
            "residue_name": first["residue_name"],
            "residue_resid": first["residue_resid"],
            "reference_fe_name": first["reference_fe_name"],
            "dominant_current_fe_name": current_fe_counts.most_common(1)[0][0],
            "n_frames": len(rows),
            "mean_distance_A": float(np.mean(distances)),
            "std_distance_A": float(np.std(distances, ddof=0)),
            "min_distance_A": float(np.min(distances)),
            "max_distance_A": float(np.max(distances)),
        })

    return summary_rows


def summarize_rmsd(rmsd_rows: Sequence[dict]) -> list[dict]:
    grouped: Dict[str, list[dict]] = defaultdict(list)
    for row in rmsd_rows:
        grouped[str(row["state"])].append(row)

    summary_rows: list[dict] = []
    for state, rows in sorted(grouped.items()):
        values = np.array([float(row["backbone_rmsd_A"]) for row in rows], dtype=float)
        summary_rows.append({
            "state": state,
            "n_frames": len(rows),
            "mean_backbone_rmsd_A": float(np.mean(values)),
            "std_backbone_rmsd_A": float(np.std(values, ddof=0)),
            "min_backbone_rmsd_A": float(np.min(values)),
            "max_backbone_rmsd_A": float(np.max(values)),
        })
    return summary_rows


def summarize_cluster_rmsd(cluster_rmsd_rows: Sequence[dict]) -> list[dict]:
    grouped: Dict[tuple[str, str, str, str], list[dict]] = defaultdict(list)
    for row in cluster_rmsd_rows:
        grouped[
            (
                str(row["state"]),
                str(row["site_label"]),
                str(row["cluster_rmsd_mode"]),
                str(row["cluster_reference"]),
            )
        ].append(row)

    summary_rows: list[dict] = []
    for (state, site_label, cluster_rmsd_mode, cluster_reference), rows in sorted(grouped.items()):
        values = np.array([float(row["cluster_site_rmsd_A"]) for row in rows], dtype=float)
        summary_rows.append({
            "state": state,
            "site_label": site_label,
            "cluster_rmsd_mode": cluster_rmsd_mode,
            "cluster_reference": cluster_reference,
            "n_frames": len(rows),
            "mean_cluster_site_rmsd_A": float(np.mean(values)),
            "std_cluster_site_rmsd_A": float(np.std(values, ddof=0)),
            "min_cluster_site_rmsd_A": float(np.min(values)),
            "max_cluster_site_rmsd_A": float(np.max(values)),
        })
    return summary_rows


def summarize_internal_distance_rmsd(internal_distance_rmsd_rows: Sequence[dict]) -> list[dict]:
    grouped: Dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in internal_distance_rmsd_rows:
        grouped[(str(row["state"]), str(row["site_label"]))].append(row)

    summary_rows: list[dict] = []
    for (state, site_label), rows in sorted(grouped.items()):
        values = np.array([float(row["internal_distance_rmsd_A"]) for row in rows], dtype=float)
        summary_rows.append({
            "state": state,
            "site_label": site_label,
            "n_frames": len(rows),
            "mean_internal_distance_rmsd_A": float(np.mean(values)),
            "std_internal_distance_rmsd_A": float(np.std(values, ddof=0)),
            "min_internal_distance_rmsd_A": float(np.min(values)),
            "max_internal_distance_rmsd_A": float(np.max(values)),
        })
    return summary_rows


def summarize_pair_distances(rows: Sequence[dict], value_key: str) -> list[dict]:
    grouped: Dict[tuple[str, str, str, str], list[dict]] = defaultdict(list)
    for row in rows:
        grouped[(str(row["state"]), str(row["site_label"]), str(row["pair_label"]), str(row["pair_type"]))].append(row)

    summary_rows: list[dict] = []
    for (state, site_label, pair_label, pair_type), group_rows in sorted(grouped.items()):
        values = np.array([float(row[value_key]) for row in group_rows], dtype=float)
        summary_rows.append({
            "state": state,
            "site_label": site_label,
            "pair_label": pair_label,
            "pair_type": pair_type,
            "n_frames": len(group_rows),
            "mean_distance_A": float(np.mean(values)),
            "std_distance_A": float(np.std(values, ddof=0)),
            "min_distance_A": float(np.min(values)),
            "max_distance_A": float(np.max(values)),
        })
    return summary_rows


def summarize_pair_types(rows: Sequence[dict], value_key: str) -> list[dict]:
    grouped: Dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    for row in rows:
        grouped[(str(row["state"]), str(row["site_label"]), str(row["pair_type"]))].append(row)

    summary_rows: list[dict] = []
    for (state, site_label, pair_type), group_rows in sorted(grouped.items()):
        values = np.array([float(row[value_key]) for row in group_rows], dtype=float)
        summary_rows.append({
            "state": state,
            "site_label": site_label,
            "pair_type": pair_type,
            "n_samples": len(group_rows),
            "mean_distance_A": float(np.mean(values)),
            "std_distance_A": float(np.std(values, ddof=0)),
            "min_distance_A": float(np.min(values)),
            "max_distance_A": float(np.max(values)),
        })
    return summary_rows


def state_order_key(state: str) -> int:
    return STATE_ORDER.index(state) if state in STATE_ORDER else len(STATE_ORDER)


def bond_order_key(bond_label: str) -> tuple[int, int]:
    site_token, residue_label = bond_label.split("_", 1)
    site_number = int(site_token.replace("site", ""))
    preferred_order = ["CM1", "CM2", "CM3", "C1O", "C2O", "C3O", "C1R", "C2R", "C3R", "CYM1", "CYM2", "CYM3"]
    residue_index = preferred_order.index(residue_label) if residue_label in preferred_order else len(preferred_order)
    return site_number, residue_index


def plot_bond_timeseries(
    bond_rows: Sequence[dict],
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    by_state: Dict[str, list[dict]] = defaultdict(list)
    for row in bond_rows:
        by_state[str(row["state"])].append(row)

    fig, ax = plt.subplots(figsize=scaled_figsize(5.8, 2.45))
    all_times: list[float] = []

    for state in sorted(by_state, key=state_order_key):
        grouped: Dict[str, list[dict]] = defaultdict(list)
        for row in by_state[state]:
            grouped[str(row["bond_label"])].append(row)

        for bond_label in sorted(grouped, key=bond_order_key):
            rows = sorted(grouped[bond_label], key=lambda row: float(row["time_ns"]))
            all_times.extend(float(row["time_ns"]) for row in rows)
            residue_label = str(rows[0]["bond_label"]).split("_", 1)[1]
            site_label = str(rows[0]["site_label"])
            line = ax.plot(
                [float(row["time_ns"]) for row in rows],
                [float(row["distance_A"]) for row in rows],
                color=get_state_color(state),
                linestyle=SITE_LINESTYLES.get(site_label, "-"),
                linewidth=1.35,
                alpha=0.9,
                label=f"{format_state_label(state)} | {residue_label}",
            )[0]
            line.set_path_effects([pe.Stroke(linewidth=1.9, foreground="white", alpha=0.65), pe.Normal()])

    base_axes(ax, "Time (ns)", "S-Fe distance (A)")
    apply_time_axis(ax, all_times)
    legend_without_duplicate_labels(ax, ncol=2, fontsize=6.8, loc="upper right")
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_bond_boxplot(
    bond_rows: Sequence[dict],
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    data_map: Dict[tuple[str, int], list[float]] = defaultdict(list)
    for row in bond_rows:
        data_map[(str(row["state"]), int(row["residue_resid"]))].append(float(row["distance_A"]))

    residue_ids = sorted({residue_resid for _, residue_resid in data_map})
    states = sorted({state for state, _ in data_map}, key=state_order_key)

    fig, ax = plt.subplots(figsize=scaled_figsize(max(3.8, 1.2 * len(residue_ids)), 2.45))
    width = 0.28
    group_gap = 1.1

    positions: list[float] = []
    datasets: list[list[float]] = []
    colors: list[str] = []
    major_positions: list[float] = []
    major_labels: list[str] = []

    cursor = 0.0
    for residue_resid in residue_ids:
        state_positions = []
        for idx, state in enumerate(states):
            position = cursor + idx * width
            positions.append(position)
            datasets.append(data_map.get((state, residue_resid), []))
            colors.append(get_state_color(state))
            state_positions.append(position)
        major_positions.append(float(np.mean(state_positions)))
        major_labels.append(format_cysteine_xlabel(residue_resid))
        cursor = state_positions[-1] + group_gap

    bp = ax.boxplot(
        datasets,
        positions=positions,
        widths=width * 0.82,
        patch_artist=True,
        showfliers=False,
    )
    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_edgecolor(SPINE_COLOR)
        patch.set_linewidth(0.9)
        patch.set_alpha(0.82)
    for artist in bp["medians"]:
        artist.set_color(MEDIAN_COLOR)
        artist.set_linewidth(1.2)
    for key in ("whiskers", "caps"):
        for artist in bp[key]:
            artist.set_color(SPINE_COLOR)
            artist.set_linewidth(0.85)

    base_axes(ax, "", "S-Fe distance (Å)")
    ax.set_xticks(major_positions)
    ax.set_xticklabels(major_labels)
    ax.tick_params(axis="x", pad=8)
    ax.tick_params(axis="x", which="major", pad=10, length=0)

    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_rmsd_timeseries(
    rmsd_rows: Sequence[dict],
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    grouped: Dict[str, list[dict]] = defaultdict(list)
    for row in rmsd_rows:
        grouped[str(row["state"])].append(row)

    fig, ax = plt.subplots(figsize=scaled_figsize(3.9, 2.15))
    all_times: list[float] = []
    for state in sorted(grouped, key=state_order_key):
        rows = sorted(grouped[state], key=lambda row: float(row["time_ns"]))
        all_times.extend(float(row["time_ns"]) for row in rows)
        line = ax.plot(
            [float(row["time_ns"]) for row in rows],
            [float(row["backbone_rmsd_A"]) for row in rows],
            color=get_state_color(state),
            linewidth=1.6,
            alpha=0.95,
            label=state,
        )[0]
        line.set_path_effects([pe.Stroke(linewidth=2.15, foreground="white", alpha=0.7), pe.Normal()])

    base_axes(ax, "Time (ns)", "Backbone RMSD (Å)")
    apply_time_axis(ax, all_times)
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_rmsd_boxplot(
    rmsd_rows: Sequence[dict],
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    grouped: Dict[str, list[float]] = defaultdict(list)
    for row in rmsd_rows:
        grouped[str(row["state"])].append(float(row["backbone_rmsd_A"]))

    states = sorted(grouped, key=state_order_key)
    fig, ax = plt.subplots(figsize=scaled_figsize(3.4, 2.5))
    bp = ax.boxplot([grouped[state] for state in states], labels=states, patch_artist=True, showfliers=False)

    for patch, state in zip(bp["boxes"], states):
        patch.set_facecolor(get_state_color(state))
        patch.set_edgecolor(SPINE_COLOR)
        patch.set_linewidth(0.9)
        patch.set_alpha(0.88)
    for artist in bp["medians"]:
        artist.set_color(MEDIAN_COLOR)
        artist.set_linewidth(1.2)
    for key in ("whiskers", "caps"):
        for artist in bp[key]:
            artist.set_color(SPINE_COLOR)
            artist.set_linewidth(0.85)

    base_axes(ax, "", "Backbone RMSD to frame 0 (A)")
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_cluster_rmsd_timeseries(
    cluster_rmsd_rows: Sequence[dict],
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    by_reference_state: Dict[str, Dict[str, list[dict]]] = defaultdict(lambda: defaultdict(list))
    for row in cluster_rmsd_rows:
        by_reference_state[str(row["cluster_reference"])][str(row["state"])].append(row)

    references = [ref for ref in DEFAULT_CLUSTER_REFERENCE_KEYS if ref in by_reference_state]
    fig, axes = plt.subplots(
        1,
        max(1, len(references)),
        figsize=scaled_figsize(3.9 * max(1, len(references)), 2.15),
        sharey=True,
        squeeze=False,
    )

    for ax, reference_name in zip(axes[0], references):
        states = sorted(by_reference_state[reference_name], key=state_order_key)
        all_times: list[float] = []
        for state in states:
            by_time: Dict[float, list[float]] = defaultdict(list)
            for row in by_reference_state[reference_name][state]:
                by_time[float(row["time_ns"])].append(float(row["cluster_site_rmsd_A"]))

            times = sorted(by_time)
            all_times.extend(times)
            means = [float(np.mean(by_time[time_ns])) for time_ns in times]
            line = ax.plot(
                times,
                means,
                color=get_state_color(state),
                linestyle="-",
                linewidth=1.7,
                alpha=0.92,
            )[0]
            line.set_path_effects([pe.Stroke(linewidth=2.25, foreground="white", alpha=0.7), pe.Normal()])
        base_axes(ax, "Time (ns)", "Cluster RMSD (Å)" if ax is axes[0][0] else "")
        apply_time_axis(ax, all_times)
        ax.set_title(Path(reference_name).stem)
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_redox_state_legend(
    states: Sequence[str],
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    fig, ax = plt.subplots(figsize=scaled_figsize(1.75, 0.58))
    ax.axis("off")
    handles = redox_legend_handles(states)
    legend = ax.legend(
        handles=handles,
        loc="center",
        ncol=len(handles),
        frameon=False,
        handlelength=1.4,
        handletextpad=0.5,
        columnspacing=1.0,
        fontsize=9,
    )
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_cluster_rmsd_boxplot(
    cluster_rmsd_rows: Sequence[dict],
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    data_map: Dict[str, Dict[str, list[float]]] = defaultdict(lambda: defaultdict(list))
    for row in cluster_rmsd_rows:
        data_map[str(row["cluster_reference"])][str(row["state"])].append(float(row["cluster_site_rmsd_A"]))

    references = [ref for ref in DEFAULT_CLUSTER_REFERENCE_KEYS if ref in data_map]
    fig, axes = plt.subplots(
        1,
        max(1, len(references)),
        figsize=scaled_figsize(3.4 * max(1, len(references)), 2.8),
        sharey=True,
        squeeze=False,
    )

    for ax, reference_name in zip(axes[0], references):
        states = sorted(data_map[reference_name], key=state_order_key)
        bp = ax.boxplot([data_map[reference_name][state] for state in states], labels=states, patch_artist=True, showfliers=False)

        for patch, state in zip(bp["boxes"], states):
            patch.set_facecolor(get_state_color(state))
            patch.set_edgecolor(SPINE_COLOR)
            patch.set_linewidth(0.9)
            patch.set_alpha(0.9)
        for artist in bp["medians"]:
            artist.set_color(MEDIAN_COLOR)
            artist.set_linewidth(1.2)
        for key in ("whiskers", "caps"):
            for artist in bp[key]:
                artist.set_color(SPINE_COLOR)
                artist.set_linewidth(0.85)

        base_axes(ax, "", "Cluster RMSD (Å)" if ax is axes[0][0] else "")
        ax.set_xticklabels([format_state_label(state) for state in states])
        ax.set_title(Path(reference_name).stem)
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_internal_distance_rmsd_timeseries(
    internal_distance_rmsd_rows: Sequence[dict],
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    by_state: Dict[str, list[dict]] = defaultdict(list)
    for row in internal_distance_rmsd_rows:
        by_state[str(row["state"])].append(row)

    fig, ax = plt.subplots(figsize=scaled_figsize(4.8, 2.3))
    all_times: list[float] = []

    for state in sorted(by_state, key=state_order_key):
        grouped: Dict[str, list[dict]] = defaultdict(list)
        for row in by_state[state]:
            grouped[str(row["site_label"])].append(row)

        for site_label in sorted(grouped, key=lambda value: int(value.replace("site", ""))):
            rows = sorted(grouped[site_label], key=lambda row: float(row["time_ns"]))
            all_times.extend(float(row["time_ns"]) for row in rows)
            ax.plot(
                [float(row["time_ns"]) for row in rows],
                [float(row["internal_distance_rmsd_A"]) for row in rows],
                color=get_state_color(state),
                linestyle=SITE_LINESTYLES.get(site_label, "-"),
                linewidth=1.45,
                alpha=0.92,
                label=f"{format_state_label(state)} | {site_label}",
            )

    base_axes(ax, "Time (ns)", "Internal-distance RMSD (A)")
    apply_time_axis(ax, all_times)
    legend_without_duplicate_labels(ax, ncol=2, fontsize=6.9, loc="upper right")
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_internal_distance_rmsd_boxplot(
    internal_distance_rmsd_rows: Sequence[dict],
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    data_map: Dict[tuple[str, str], list[float]] = defaultdict(list)
    for row in internal_distance_rmsd_rows:
        data_map[(str(row["state"]), str(row["site_label"]))].append(float(row["internal_distance_rmsd_A"]))

    site_labels = sorted({site_label for _, site_label in data_map}, key=lambda value: int(value.replace("site", "")))
    states = sorted({state for state, _ in data_map}, key=state_order_key)

    fig, ax = plt.subplots(figsize=scaled_figsize(max(4.8, 0.95 * len(site_labels)), 2.8))
    width = 0.32
    x = np.arange(len(site_labels), dtype=float)

    for idx, state in enumerate(states):
        positions = x + ((idx - (len(states) - 1) / 2.0) * width)
        datasets = [data_map.get((state, site_label), []) for site_label in site_labels]
        bp = ax.boxplot(datasets, positions=positions, widths=width * 0.9, patch_artist=True, showfliers=False)
        style_boxplot(bp, get_state_color(state))

    base_axes(ax, "", "Internal-distance RMSD (A)")
    ax.set_xticks(x)
    ax.set_xticklabels(site_labels)
    ax.legend(
        handles=[plt.Line2D([0], [0], color=get_state_color(state), lw=6) for state in states],
        labels=states,
        frameon=False,
        loc="upper right",
        fontsize=8.0,
    )
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_pair_distance_timeseries(
    rows: Sequence[dict],
    ylabel: str,
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    by_state: Dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_state[str(row["state"])].append(row)

    fig, ax = plt.subplots(figsize=scaled_figsize(6.4, 2.6))
    all_times: list[float] = []

    for state in sorted(by_state, key=state_order_key):
        grouped: Dict[tuple[str, str], list[dict]] = defaultdict(list)
        for row in by_state[state]:
            grouped[(str(row["site_label"]), str(row["pair_label"]))].append(row)

        for (site_label, pair_label), group_rows in sorted(
            grouped.items(),
            key=lambda item: (int(item[0][0].replace("site", "")), item[0][1]),
        ):
            group_rows = sorted(group_rows, key=lambda row: float(row["time_ns"]))
            all_times.extend(float(row["time_ns"]) for row in group_rows)
            pair_type = str(group_rows[0]["pair_type"])
            ax.plot(
                [float(row["time_ns"]) for row in group_rows],
                [float(row["distance_A"]) for row in group_rows],
                color=get_state_color(state),
                linestyle=SITE_LINESTYLES.get(site_label, "-"),
                linewidth=1.15,
                alpha=0.75 if pair_type in {"nonbonded_like", "opposite_like"} else 0.88,
                label=f"{format_state_label(state)} | {site_label}:{pair_label}",
            )

    base_axes(ax, "Time (ns)", ylabel)
    apply_time_axis(ax, all_times)
    legend_without_duplicate_labels(ax, ncol=2, fontsize=5.8, loc="upper right")
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_pair_distance_boxplot(
    rows: Sequence[dict],
    ylabel: str,
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    grouped: Dict[tuple[str, str], list[float]] = defaultdict(list)
    for row in rows:
        grouped[(str(row["state"]), f"{row['site_label']}:{row['pair_label']}")].append(float(row["distance_A"]))

    pair_labels = sorted({pair_label for _, pair_label in grouped})
    states = sorted({state for state, _ in grouped}, key=state_order_key)

    fig, ax = plt.subplots(figsize=scaled_figsize(max(8.0, 0.38 * len(pair_labels)), 3.2))
    width = 0.32
    x = np.arange(len(pair_labels), dtype=float)

    for idx, state in enumerate(states):
        positions = x + ((idx - (len(states) - 1) / 2.0) * width)
        datasets = [grouped.get((state, pair_label), []) for pair_label in pair_labels]
        bp = ax.boxplot(datasets, positions=positions, widths=width * 0.9, patch_artist=True, showfliers=False)
        style_boxplot(bp, get_state_color(state))

    base_axes(ax, "", ylabel)
    ax.set_xticks(x)
    ax.set_xticklabels(pair_labels, rotation=65, ha="right")
    ax.legend(
        handles=[plt.Line2D([0], [0], color=get_state_color(state), lw=6) for state in states],
        labels=states,
        frameon=False,
        loc="upper right",
        fontsize=8.0,
    )
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_distance_histograms_by_state(
    rows: Sequence[dict],
    value_key: str,
    xlabel: str,
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    grouped: Dict[str, list[float]] = defaultdict(list)
    for row in rows:
        grouped[str(row["state"])].append(float(row[value_key]))

    fig, ax = plt.subplots(figsize=scaled_figsize(3.6, 2.5))
    for state in sorted(grouped, key=state_order_key):
        values = np.asarray(grouped[state], dtype=float)
        ax.hist(
            values,
            bins=40,
            density=True,
            histtype="stepfilled",
            color=get_state_color(state),
            alpha=0.35,
            edgecolor=get_state_color(state),
            linewidth=0.9,
            label=format_state_label(state),
        )
        add_mean_line(ax, float(np.mean(values)), get_state_color(state))
    base_axes(ax, xlabel, "Density")
    legend_without_duplicate_labels(ax, fontsize=7.0, loc="upper right")
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_pair_type_boxplot(
    rows: Sequence[dict],
    ylabel: str,
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    grouped: Dict[tuple[str, str], list[float]] = defaultdict(list)
    for row in rows:
        grouped[(str(row["state"]), str(row["pair_type"]))].append(float(row["distance_A"]))

    pair_types = sorted({pair_type for _, pair_type in grouped})
    states = sorted({state for state, _ in grouped}, key=state_order_key)
    fig, ax = plt.subplots(figsize=scaled_figsize(max(4.5, 1.25 * len(pair_types)), 2.8))
    width = 0.32
    x = np.arange(len(pair_types), dtype=float)

    for idx, state in enumerate(states):
        positions = x + ((idx - (len(states) - 1) / 2.0) * width)
        datasets = [grouped.get((state, pair_type), []) for pair_type in pair_types]
        bp = ax.boxplot(datasets, positions=positions, widths=width * 0.9, patch_artist=True, showfliers=False)
        style_boxplot(bp, get_state_color(state))

    base_axes(ax, "", ylabel)
    ax.set_xticks(x)
    ax.set_xticklabels(pair_types, rotation=20, ha="right")
    ax.legend(
        handles=[plt.Line2D([0], [0], color=get_state_color(state), lw=6) for state in states],
        labels=states,
        frameon=False,
        loc="upper right",
        fontsize=8.0,
    )
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def plot_combined_summary(
    bond_rows: Sequence[dict],
    rmsd_rows: Sequence[dict],
    cluster_rmsd_rows: Sequence[dict],
    internal_distance_rmsd_rows: Sequence[dict],
    outbase: Path,
    formats: Sequence[str],
    dpi: int,
) -> None:
    fig = plt.figure(figsize=scaled_figsize(10.0, 10.0))
    gs = fig.add_gridspec(4, 2, height_ratios=[1.0, 1.0, 1.0, 1.0], width_ratios=[1.3, 1.0], hspace=0.4, wspace=0.28)

    ax_bond_s1 = fig.add_subplot(gs[0, 0])
    ax_bond_s2 = fig.add_subplot(gs[1, 0], sharex=ax_bond_s1)
    ax_cluster = fig.add_subplot(gs[2, 0], sharex=ax_bond_s1)
    ax_internal = fig.add_subplot(gs[3, 0], sharex=ax_bond_s1)
    ax_rmsd = fig.add_subplot(gs[0, 1])
    ax_rmsd_box = fig.add_subplot(gs[1, 1])
    ax_cluster_box = fig.add_subplot(gs[2, 1])
    ax_internal_box = fig.add_subplot(gs[3, 1])

    state_to_ax = {"S1_UB3LYP": ax_bond_s1, "S2_UB3LYP": ax_bond_s2}
    bond_grouped: Dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in bond_rows:
        bond_grouped[(str(row["state"]), str(row["bond_label"]))].append(row)

    for (state, bond_label), rows in sorted(
        bond_grouped.items(),
        key=lambda item: (state_order_key(item[0][0]), bond_order_key(item[0][1])),
    ):
        ax = state_to_ax.get(state)
        if ax is None:
            continue
        rows = sorted(rows, key=lambda row: float(row["time_ns"]))
        residue_label = str(rows[0]["bond_label"]).split("_", 1)[1]
        site_label = str(rows[0]["site_label"])
        ax.plot(
            [float(row["time_ns"]) for row in rows],
            [float(row["distance_A"]) for row in rows],
            color=RESIDUE_COLORS.get(residue_label, OKABE_ITO["black"]),
            linestyle=SITE_LINESTYLES.get(site_label, "-"),
            label=bond_label,
        )

    for state, ax in state_to_ax.items():
        base_axes(ax, "Time (ns)", "S-Fe distance (A)")
        state_times = [float(row["time_ns"]) for row in bond_rows if str(row["state"]) == state]
        apply_time_axis(ax, state_times)
        ax.set_title(format_state_label(state))
        legend_without_duplicate_labels(ax, ncol=3, fontsize=7.0, loc="upper right")

    cluster_grouped: Dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in cluster_rmsd_rows:
        cluster_grouped[(str(row["state"]), str(row["site_label"]))].append(row)

    for (state, site_label), rows in sorted(
        cluster_grouped.items(),
        key=lambda item: (state_order_key(item[0][0]), int(item[0][1].replace("site", ""))),
    ):
        by_time: Dict[float, list[float]] = defaultdict(list)
        for row in rows:
            by_time[float(row["time_ns"])].append(float(row["cluster_site_rmsd_A"]))
        times = sorted(by_time)
        ax_cluster.plot(
            times,
            [float(np.mean(by_time[time_ns])) for time_ns in times],
            color=get_state_color(state),
            linestyle=SITE_LINESTYLES.get(site_label, "-"),
            label=f"{state}:{site_label}",
        )

    base_axes(ax_cluster, "Time (ns)", "Cluster-site RMSD (A)")
    apply_time_axis(ax_cluster, [float(row["time_ns"]) for row in cluster_rmsd_rows])
    legend_without_duplicate_labels(ax_cluster, ncol=2, fontsize=7.0, loc="upper right")

    internal_grouped: Dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in internal_distance_rmsd_rows:
        internal_grouped[(str(row["state"]), str(row["site_label"]))].append(row)

    for (state, site_label), rows in sorted(
        internal_grouped.items(),
        key=lambda item: (state_order_key(item[0][0]), int(item[0][1].replace("site", ""))),
    ):
        rows = sorted(rows, key=lambda row: float(row["time_ns"]))
        ax_internal.plot(
            [float(row["time_ns"]) for row in rows],
            [float(row["internal_distance_rmsd_A"]) for row in rows],
            color=get_state_color(state),
            linestyle=SITE_LINESTYLES.get(site_label, "-"),
            label=f"{state}:{site_label}",
        )

    base_axes(ax_internal, "Time (ns)", "Internal-distance RMSD (A)")
    apply_time_axis(ax_internal, [float(row["time_ns"]) for row in internal_distance_rmsd_rows])
    legend_without_duplicate_labels(ax_internal, ncol=2, fontsize=7.0, loc="upper right")

    rmsd_grouped: Dict[str, list[dict]] = defaultdict(list)
    for row in rmsd_rows:
        rmsd_grouped[str(row["state"])].append(row)

    for state in sorted(rmsd_grouped, key=state_order_key):
        rows = sorted(rmsd_grouped[state], key=lambda row: float(row["time_ns"]))
        ax_rmsd.plot(
            [float(row["time_ns"]) for row in rows],
            [float(row["backbone_rmsd_A"]) for row in rows],
            color=get_state_color(state),
            label=state,
        )

    base_axes(ax_rmsd, "Time (ns)", "Backbone RMSD (A)")
    apply_time_axis(ax_rmsd, [float(row["time_ns"]) for row in rmsd_rows])
    ax_rmsd.legend(frameon=False, loc="upper left")

    states = sorted(rmsd_grouped, key=state_order_key)
    bp = ax_rmsd_box.boxplot(
        [[float(row["backbone_rmsd_A"]) for row in rmsd_grouped[state]] for state in states],
        labels=states,
        patch_artist=True,
        showfliers=False,
    )
    for patch, state in zip(bp["boxes"], states):
        patch.set_facecolor(get_state_color(state))
        patch.set_edgecolor(SPINE_COLOR)
        patch.set_linewidth(0.9)
        patch.set_alpha(0.88)
    for artist in bp["medians"]:
        artist.set_color(MEDIAN_COLOR)
        artist.set_linewidth(1.2)
    for key in ("whiskers", "caps"):
        for artist in bp[key]:
            artist.set_color(SPINE_COLOR)
            artist.set_linewidth(0.85)

    base_axes(ax_rmsd_box, "", "Backbone RMSD (A)")

    cluster_box_grouped: Dict[str, list[float]] = defaultdict(list)
    for row in cluster_rmsd_rows:
        cluster_box_grouped[str(row["state"])].append(float(row["cluster_site_rmsd_A"]))

    cluster_states = sorted(cluster_box_grouped, key=state_order_key)
    bp_cluster = ax_cluster_box.boxplot(
        [cluster_box_grouped[state] for state in cluster_states],
        labels=cluster_states,
        patch_artist=True,
        showfliers=False,
    )
    for patch, state in zip(bp_cluster["boxes"], cluster_states):
        patch.set_facecolor(get_state_color(state))
        patch.set_edgecolor(SPINE_COLOR)
        patch.set_linewidth(0.9)
        patch.set_alpha(0.88)
    for artist in bp_cluster["medians"]:
        artist.set_color(MEDIAN_COLOR)
        artist.set_linewidth(1.2)
    for key in ("whiskers", "caps"):
        for artist in bp_cluster[key]:
            artist.set_color(SPINE_COLOR)
            artist.set_linewidth(0.85)

    base_axes(ax_cluster_box, "", "Cluster-site RMSD (A)")

    internal_box_grouped: Dict[str, list[float]] = defaultdict(list)
    for row in internal_distance_rmsd_rows:
        internal_box_grouped[str(row["state"])].append(float(row["internal_distance_rmsd_A"]))

    internal_states = sorted(internal_box_grouped, key=state_order_key)
    bp_internal = ax_internal_box.boxplot(
        [internal_box_grouped[state] for state in internal_states],
        labels=internal_states,
        patch_artist=True,
        showfliers=False,
    )
    for patch, state in zip(bp_internal["boxes"], internal_states):
        patch.set_facecolor(get_state_color(state))
        patch.set_edgecolor(SPINE_COLOR)
        patch.set_linewidth(0.9)
        patch.set_alpha(0.88)
    for artist in bp_internal["medians"]:
        artist.set_color(MEDIAN_COLOR)
        artist.set_linewidth(1.2)
    for key in ("whiskers", "caps"):
        for artist in bp_internal[key]:
            artist.set_color(SPINE_COLOR)
            artist.set_linewidth(0.85)

    base_axes(ax_internal_box, "", "Internal-distance RMSD (A)")
    fig.tight_layout()
    save_figure(fig, outbase, formats, dpi)


def write_metadata(path: Path, definitions: Iterable[BondDefinition]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = [
        {
            "state": definition.state,
            "site_label": definition.site_label,
            "bond_label": definition.bond_label,
            "cluster_resid": definition.cluster_resid,
            "cluster_resindex": definition.cluster_resindex,
            "residue_name": definition.residue_name,
            "residue_resid": definition.residue_resid,
            "residue_resindex": definition.residue_resindex,
            "reference_fe_name": definition.reference_fe_name,
        }
        for definition in definitions
    ]
    with path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)


def parse_run_arg(item: str) -> tuple[str, Path]:
    if "=" not in item:
        raise SystemExit(f"Invalid --run value '{item}'. Expected STATE=PATH.")
    state, path_str = item.split("=", 1)
    state = state.strip()
    path_str = path_str.strip()
    if not state or not path_str:
        raise SystemExit(f"Invalid --run value '{item}'. Expected STATE=PATH.")
    return state, Path(path_str)


def parse_args() -> argparse.Namespace:
    base_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(
        description="Measure CM1/CM2/CM3-SF4 bond lengths and overall RMSD for the FeS test runs."
    )
    parser.add_argument(
        "--run",
        action="append",
        default=None,
        help="Named run in the form STATE=PATH. Can be supplied multiple times.",
    )
    parser.add_argument("--s1-dir", type=Path, default=base_dir / "FEO")
    parser.add_argument("--s2-dir", type=Path, default=base_dir / "FER")
    parser.add_argument("--outdir", type=Path, default=base_dir / "fes_parameter_analysis")
    parser.add_argument("--gro-name", type=str, default="npt.gro", help="Topology/coordinate file name in each run dir")
    parser.add_argument("--xtc-name", type=str, default="md_whole_nojump_100.xtc", help="Trajectory file name in each run dir")
    parser.add_argument("--stride", type=int, default=1, help="Frame stride for measurement")
    parser.add_argument(
        "--rmsd-selection",
        type=str,
        default="(protein and backbone) or ((resname CM1 CM2 CM3 C1O C2O C3O C1R C2R C3R) and name N CA C O)",
        help="MDAnalysis selection used for the overall RMSD calculation",
    )
    parser.add_argument(
        "--cluster-rmsd-mode",
        type=str,
        default="sf4",
        choices=["sf4", "sf4_sg"],
        help="Use only the 8 SF4 atoms ('sf4') or SF4 plus coordinating cysteine SG atoms ('sf4_sg')",
    )
    parser.add_argument(
        "--cluster-reference-dir",
        type=Path,
        default=base_dir / "references",
        help="Primary directory containing the SF4 reference PDBs; onechain references are preferred and crystal structures are used as fallback",
    )
    parser.add_argument("--format", nargs="+", default=["png", "pdf"], choices=["png", "pdf", "svg"])
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument("-v", "--verbose", action="count", default=0)
    return parser.parse_args()


def validate_inputs(run_specs: Sequence[RunSpec]) -> None:
    missing = [str(path) for spec in run_specs for path in (spec.gro, spec.xtc) if not path.exists()]
    if missing:
        raise SystemExit("Missing required input files:\n" + "\n".join(missing))


def main() -> None:
    args = parse_args()
    setup_logging(args.verbose)
    set_pub_style()
    require_mdanalysis()

    if args.run:
        run_specs = []
        for item in args.run:
            state, run_dir = parse_run_arg(item)
            run_specs.append(RunSpec(state=state, gro=run_dir / args.gro_name, xtc=run_dir / args.xtc_name))
    else:
        run_specs = [
            RunSpec(state="FEO", gro=args.s1_dir / args.gro_name, xtc=args.s1_dir / args.xtc_name),
            RunSpec(state="FER", gro=args.s2_dir / args.gro_name, xtc=args.s2_dir / args.xtc_name),
        ]

    global STATE_ORDER
    STATE_ORDER = [spec.state for spec in run_specs]
    validate_inputs(run_specs)
    if not args.cluster_reference_dir.exists():
        raise SystemExit(f"Missing cluster reference directory: {args.cluster_reference_dir}")
    repo_root = Path(__file__).resolve().parents[2]
    fallback_reference_dir = repo_root / "Structure generation" / "IspG" / "Crystal_structures_IspG"
    cluster_reference_dirs = [args.cluster_reference_dir]
    if fallback_reference_dir != args.cluster_reference_dir and fallback_reference_dir.exists():
        cluster_reference_dirs.append(fallback_reference_dir)

    bond_rows: list[dict] = []
    rmsd_rows: list[dict] = []
    cluster_rmsd_rows: list[dict] = []
    internal_distance_rmsd_rows: list[dict] = []
    fe_fe_rows: list[dict] = []
    fe_s_rows: list[dict] = []
    all_definitions: list[BondDefinition] = []

    for spec in run_specs:
        state_bonds, state_rmsd, state_cluster_rmsd, state_internal_rmsd, state_fe_fe, state_fe_s, definitions = measure_run(
            spec=spec,
            stride=max(1, int(args.stride)),
            rmsd_selection=args.rmsd_selection,
            cluster_rmsd_mode=args.cluster_rmsd_mode,
            cluster_reference_dirs=cluster_reference_dirs,
        )
        bond_rows.extend(state_bonds)
        rmsd_rows.extend(state_rmsd)
        cluster_rmsd_rows.extend(state_cluster_rmsd)
        internal_distance_rmsd_rows.extend(state_internal_rmsd)
        fe_fe_rows.extend(state_fe_fe)
        fe_s_rows.extend(state_fe_s)
        all_definitions.extend(definitions)

    bond_rows.sort(key=lambda row: (state_order_key(str(row["state"])), bond_order_key(str(row["bond_label"])), int(row["frame"])))
    rmsd_rows.sort(key=lambda row: (state_order_key(str(row["state"])), int(row["frame"])))
    cluster_rmsd_rows.sort(
        key=lambda row: (
            state_order_key(str(row["state"])),
            str(row["cluster_reference"]),
            str(row["site_label"]),
            int(row["frame"]),
        )
    )
    internal_distance_rmsd_rows.sort(key=lambda row: (state_order_key(str(row["state"])), str(row["site_label"]), int(row["frame"])))
    fe_fe_rows.sort(key=lambda row: (state_order_key(str(row["state"])), str(row["site_label"]), str(row["pair_label"]), int(row["frame"])))
    fe_s_rows.sort(key=lambda row: (state_order_key(str(row["state"])), str(row["site_label"]), str(row["pair_label"]), int(row["frame"])))

    bond_summary = summarize_bonds(bond_rows)
    rmsd_summary = summarize_rmsd(rmsd_rows)
    cluster_rmsd_summary = summarize_cluster_rmsd(cluster_rmsd_rows)
    internal_distance_rmsd_summary = summarize_internal_distance_rmsd(internal_distance_rmsd_rows)
    fe_fe_summary = summarize_pair_distances(fe_fe_rows, "distance_A")
    fe_s_summary = summarize_pair_distances(fe_s_rows, "distance_A")
    fe_fe_type_summary = summarize_pair_types(fe_fe_rows, "distance_A")
    fe_s_type_summary = summarize_pair_types(fe_s_rows, "distance_A")

    csv_dir = args.outdir / "csv"
    plots_dir = args.outdir / "plots"
    metadata_dir = args.outdir / "metadata"

    write_csv(
        csv_dir / "bond_lengths_timeseries.csv",
        bond_rows,
        [
            "state",
            "frame",
            "time_ns",
            "site_label",
            "bond_label",
            "cluster_resid",
            "residue_name",
            "residue_resid",
            "reference_fe_name",
            "current_fe_name",
            "distance_A",
        ],
    )
    write_csv(
        csv_dir / "bond_lengths_summary.csv",
        bond_summary,
        [
            "state",
            "bond_label",
            "site_label",
            "residue_name",
            "residue_resid",
            "reference_fe_name",
            "dominant_current_fe_name",
            "n_frames",
            "mean_distance_A",
            "std_distance_A",
            "min_distance_A",
            "max_distance_A",
        ],
    )
    write_csv(
        csv_dir / "rmsd_timeseries.csv",
        rmsd_rows,
        ["state", "frame", "time_ns", "backbone_rmsd_A"],
    )
    write_csv(
        csv_dir / "rmsd_summary.csv",
        rmsd_summary,
        ["state", "n_frames", "mean_backbone_rmsd_A", "std_backbone_rmsd_A", "min_backbone_rmsd_A", "max_backbone_rmsd_A"],
    )
    write_csv(
        csv_dir / "cluster_site_rmsd_timeseries.csv",
        cluster_rmsd_rows,
        ["state", "frame", "time_ns", "site_label", "cluster_rmsd_mode", "cluster_reference", "reference_site_id", "cluster_site_rmsd_A"],
    )
    write_csv(
        csv_dir / "cluster_site_rmsd_summary.csv",
        cluster_rmsd_summary,
        ["state", "site_label", "cluster_rmsd_mode", "cluster_reference", "n_frames", "mean_cluster_site_rmsd_A", "std_cluster_site_rmsd_A", "min_cluster_site_rmsd_A", "max_cluster_site_rmsd_A"],
    )
    write_csv(
        csv_dir / "sf4_internal_distance_rmsd_timeseries.csv",
        internal_distance_rmsd_rows,
        ["state", "frame", "time_ns", "site_label", "internal_distance_rmsd_A"],
    )
    write_csv(
        csv_dir / "sf4_internal_distance_rmsd_summary.csv",
        internal_distance_rmsd_summary,
        ["state", "site_label", "n_frames", "mean_internal_distance_rmsd_A", "std_internal_distance_rmsd_A", "min_internal_distance_rmsd_A", "max_internal_distance_rmsd_A"],
    )
    write_csv(
        csv_dir / "sf4_fe_fe_distances_timeseries.csv",
        fe_fe_rows,
        ["state", "frame", "time_ns", "site_label", "pair_label", "pair_type", "distance_A"],
    )
    write_csv(
        csv_dir / "sf4_fe_fe_distances_summary.csv",
        fe_fe_summary,
        ["state", "site_label", "pair_label", "pair_type", "n_frames", "mean_distance_A", "std_distance_A", "min_distance_A", "max_distance_A"],
    )
    write_csv(
        csv_dir / "sf4_fe_fe_pairtype_summary.csv",
        fe_fe_type_summary,
        ["state", "site_label", "pair_type", "n_samples", "mean_distance_A", "std_distance_A", "min_distance_A", "max_distance_A"],
    )
    write_csv(
        csv_dir / "sf4_fe_s_distances_timeseries.csv",
        fe_s_rows,
        ["state", "frame", "time_ns", "site_label", "pair_label", "pair_type", "distance_A"],
    )
    write_csv(
        csv_dir / "sf4_fe_s_distances_summary.csv",
        fe_s_summary,
        ["state", "site_label", "pair_label", "pair_type", "n_frames", "mean_distance_A", "std_distance_A", "min_distance_A", "max_distance_A"],
    )
    write_csv(
        csv_dir / "sf4_fe_s_pairtype_summary.csv",
        fe_s_type_summary,
        ["state", "site_label", "pair_type", "n_samples", "mean_distance_A", "std_distance_A", "min_distance_A", "max_distance_A"],
    )
    write_metadata(metadata_dir / "bond_site_definitions.json", all_definitions)

    plot_bond_timeseries(bond_rows, plots_dir / "bond_lengths_timeseries", args.format, args.dpi)
    plot_bond_boxplot(bond_rows, plots_dir / "bond_lengths_boxplot", args.format, args.dpi)
    plot_distance_histograms_by_state(bond_rows, "distance_A", "S-Fe distance (A)", plots_dir / "bond_lengths_histogram", args.format, args.dpi)
    plot_rmsd_timeseries(rmsd_rows, plots_dir / "rmsd_timeseries", args.format, args.dpi)
    plot_rmsd_boxplot(rmsd_rows, plots_dir / "rmsd_boxplot", args.format, args.dpi)
    plot_cluster_rmsd_timeseries(cluster_rmsd_rows, plots_dir / "cluster_site_rmsd_timeseries", args.format, args.dpi)
    plot_cluster_rmsd_boxplot(cluster_rmsd_rows, plots_dir / "cluster_site_rmsd_boxplot", args.format, args.dpi)
    plot_redox_state_legend(sorted({str(row["state"]) for row in cluster_rmsd_rows}, key=state_order_key), plots_dir / "redox_state_legend", args.format, args.dpi)
    plot_internal_distance_rmsd_timeseries(internal_distance_rmsd_rows, plots_dir / "sf4_internal_distance_rmsd_timeseries", args.format, args.dpi)
    plot_internal_distance_rmsd_boxplot(internal_distance_rmsd_rows, plots_dir / "sf4_internal_distance_rmsd_boxplot", args.format, args.dpi)
    plot_pair_distance_timeseries(fe_fe_rows, "Fe-Fe distance (A)", plots_dir / "sf4_fe_fe_distances_timeseries", args.format, args.dpi)
    plot_pair_distance_boxplot(fe_fe_rows, "Fe-Fe distance (A)", plots_dir / "sf4_fe_fe_distances_boxplot", args.format, args.dpi)
    plot_pair_type_boxplot(fe_fe_rows, "Fe-Fe distance (A)", plots_dir / "sf4_fe_fe_pairtypes_boxplot", args.format, args.dpi)
    plot_distance_histograms_by_state(fe_fe_rows, "distance_A", "Fe-Fe distance (A)", plots_dir / "sf4_fe_fe_distances_histogram", args.format, args.dpi)
    plot_pair_distance_timeseries(fe_s_rows, "Inorganic Fe-S distance (A)", plots_dir / "sf4_fe_s_distances_timeseries", args.format, args.dpi)
    plot_pair_distance_boxplot(fe_s_rows, "Inorganic Fe-S distance (A)", plots_dir / "sf4_fe_s_distances_boxplot", args.format, args.dpi)
    plot_pair_type_boxplot(fe_s_rows, "Inorganic Fe-S distance (A)", plots_dir / "sf4_fe_s_pairtypes_boxplot", args.format, args.dpi)
    plot_distance_histograms_by_state(fe_s_rows, "distance_A", "Inorganic Fe-S distance (A)", plots_dir / "sf4_fe_s_distances_histogram", args.format, args.dpi)
    plot_combined_summary(bond_rows, rmsd_rows, cluster_rmsd_rows, internal_distance_rmsd_rows, plots_dir / "fes_parameter_summary", args.format, args.dpi)

    logging.warning("Done. Output written to %s", args.outdir.resolve())


if __name__ == "__main__":
    main()
