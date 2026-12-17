#!/usr/bin/env python
"""
Step 4: how close can anything from the solvent get to the [4Fe-4S] cluster?

For each IspG structure (FldA and FMN removed, MEcPP kept where present) a probe
sphere of radius p is rolled over the protein on a grid: a grid point is free if
no heavy atom lies within r_vdW + p, and only free points connected to the box
boundary count (buried cavities and the closed substrate pocket do not). The
result is the closest approach of a probe centre to any atom of the FldA-proximal
cluster, over all directions (d_min) and over the FldA-facing half-space only
(d_face: probe points within 90 deg of the cluster -> FMN direction of that structure).
It bounds how close any part of a partner protein can get without IspG changing its
conformation.

Structures: the rigid MD starting receptors (ZDOCK open #3, HDOCK closed #22) and
the NHQ MD cluster medoids. NSQ medoids are skipped: the exported NSQ medoid structures lack the
cluster-ligand Cys 270/273/305 (README, data notes), which would expose the cluster.
Output: probe_depth.csv (one row per structure and probe radius); `probe_depth.py dock` writes
probe_depth_dock.csv for the docking poses that passed the paper filter.
"""
import csv
import glob
import os

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from extract_geometry import AA, DOCK, OUTPUTS, REF_CLOSED, REF_OPEN, parse_pdb

HERE = os.path.dirname(os.path.abspath(__file__))
# ============================== INPUTS =====================================
OUT_CSV = os.path.join(HERE, "probe_depth.csv")
OUT_CSV_DOCK = os.path.join(HERE, "probe_depth_dock.csv")   # `probe_depth.py dock`
GEOMETRY_CSV = os.path.join(HERE, "geometry.csv")
REPO_ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
RADII = np.round(np.arange(1.4, 7.01, 0.2), 2)   # probe radii (A), all structures
MAX_PROBE = RADII.max()
BOX = 30.0           # half-width (A) of the grid box around the cluster
MD_CONDS = ["nhq_open", "nhq_closed"]
SPACING = float(os.environ.get("PROBE_SPACING", 0.5))   # grid (A); 1.0 for a quick look
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "FE": 1.40}
# ===========================================================================


def load(path):
    """-> heavy xyz, radii, proximal-cluster xyz (cluster nearest the FMN), FMN xyz"""
    xyz, rad, clusters, fmn = [], [], [], None
    for s in parse_pdb(path):
        n_ca = sum(1 for a in s["atoms"] if a[0] == "CA" and a[1] in AA)
        res = {}
        for a, x in zip(s["atoms"], s["xyz"]):
            res.setdefault((a[1], a[2]), []).append((a, x))
        for (rn, _), atoms in res.items():
            heavy = [(a, x) for a, x in atoms if a[3] != "H"]
            if rn == "FMN" or (rn not in AA and len(heavy) == 31 and any(a[3] == "P" for a, _ in heavy)):
                fmn = np.array([x for _, x in heavy])
                continue
            if 160 <= n_ca <= 190:                   # FldA (MD chain B; docking: 2nd half of chain A)
                continue
            if rn not in AA and any(a[3] == "FE" for a, _ in heavy):
                clusters.append(np.array([x for a, x in heavy if a[3] in ("FE", "S")]))
            for a, x in heavy:
                xyz.append(x); rad.append(VDW.get(a[3], 1.70))
    assert fmn is not None and len(clusters) == 2, (path, fmn is None, len(clusters))
    prox = min(clusters, key=lambda c: np.linalg.norm(fmn[:, None] - c[None], axis=2).min())
    return np.array(xyz), np.array(rad), prox, fmn


def surface_grid(xyz, rad, clu):
    """grid of +-BOX A around the cluster: distance of each point to the nearest atom surface"""
    lo = clu.mean(0) - BOX
    n = int(2 * BOX / SPACING) + 1
    g = lo + np.stack(np.meshgrid(*[np.arange(n) * SPACING] * 3, indexing="ij"), -1).reshape(-1, 3)
    near = np.linalg.norm(xyz - clu.mean(0), axis=1) < BOX * 1.8
    surf = np.full(len(g), np.inf)
    for r in np.unique(rad[near]):
        d, _ = cKDTree(xyz[near & (rad == r)]).query(g, distance_upper_bound=MAX_PROBE + r + 1)
        surf = np.minimum(surf, d - r)
    return g, surf.reshape(n, n, n)


def closest_approach(g, surf, clu, fmn, p):
    """free = probe centre fits (surface distance > p); bulk = free and connected to the box edge
    (only the box around the cluster is gridded: anything reaching its edge counts as bulk)"""
    lab, _ = ndimage.label(surf > p)
    edge = np.unique(np.concatenate([lab[0].ravel(), lab[-1].ravel(), lab[:, 0].ravel(),
                                     lab[:, -1].ravel(), lab[:, :, 0].ravel(), lab[:, :, -1].ravel()]))
    pts = g[np.isin(lab, edge[edge > 0]).ravel()]
    d, _ = cKDTree(clu).query(pts)
    face = (pts - clu.mean(0)) @ (fmn.mean(0) - clu.mean(0)) > 0
    return float(d.min()), float(d[face].min())


def jobs():
    yield "start", "open", "ZDOCK open #3", REF_OPEN, RADII
    yield "start", "closed", "HDOCK closed #22", REF_CLOSED, RADII
    for c in MD_CONDS:
        for f in sorted(glob.glob(os.path.join(OUTPUTS, c, "rep*", "rmsd_middle_top20_reps_dry",
                                               "Cluster_[0-9][0-9][0-9][0-9]_dry.pdb"))):
            rep = f.split(os.sep)[-3]
            yield "md", c, f"{rep}/{os.path.basename(f)[:12]}", f, RADII


def jobs_dock():
    """docking poses that passed the paper filter: same rigid receptor per state, but each pose
    defines its own FldA-facing side"""
    for r in csv.DictReader(open(GEOMETRY_CSV)):
        if r["kind"] == "dock" and r["paper_pass"] == "1":
            yield "dock", r["state"], f"{r['group']} {r['state']} #{r['id']}", os.path.join(REPO_ROOT, r["file"]), RADII


def main(dock=False):
    rows = []
    out = OUT_CSV_DOCK if dock else OUT_CSV
    for kind, cond, name, path, radii in (jobs_dock() if dock else jobs()):
        xyz, rad, clu, fmn = load(path)
        g, surf = surface_grid(xyz, rad, clu)
        for p in radii:
            d_min, d_face = closest_approach(g, surf, clu, fmn, p)
            rows.append(dict(kind=kind, cond=cond, structure=name, probe=p, d_min=round(d_min, 2),
                             d_face=round(d_face, 2),
                             file=os.path.relpath(path, os.path.join(HERE, "..", ".."))))
        print(kind, cond, name, " ".join(f"{r['d_face']:.1f}" for r in rows[-len(radii):]), flush=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    print("wrote", out)


if __name__ == "__main__":
    import sys
    main(dock="dock" in sys.argv[1:])
