## script to measure the distance between the FMN N5 atom and the Fe atom of the cluster in each HDOCK model

"""
Compute the minimum distance between FMN and the fe4 atom of SF4 clusters
for a series of docked complexes (e.g. HDOCK output models).

- Cofactor A: FMN (all atoms, by resname FMN)
- Cofactor B: fe4 atom in SF4 clusters (resname SF4 and atom name fe4)
- If there are two clusters, we take the min distance to the two fe4 atoms.

Requires:
    pip install MDAnalysis
"""

import sys as _sys, pathlib as _pathlib
_sys.path.insert(0, str(_pathlib.Path(__file__).parents[1]))

import glob
import os
import csv

import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

# ========= USER SETTINGS =========

# Glob pattern for your HDOCK output models
STRUCTURE_GLOB = "./open/*.pdb"

# Selections for the cofactors
FMN_SEL = "resname FMN"                 # Cofactor A
FE4_SEL = "resname SF4 and name FE4"    # Cofactor B (FE4 atoms of SF4 clusters)

# Output CSV file
OUTPUT_CSV = "fmn_sf4_fe4_mindist_open.csv"

# =================================


def fmn_fe4_min_distance(universe):
    """Return min distance between FMN (any atom) and FE4 atoms of SF4 clusters.

    Also returns info about which FE4 atom (cluster) is closest.
    """
    fmn = universe.select_atoms(FMN_SEL)
    fe4_atoms = universe.select_atoms(FE4_SEL)

    if len(fmn) == 0:
        raise ValueError(f"FMN selection '{FMN_SEL}' returned 0 atoms.")
    if len(fe4_atoms) == 0:
        raise ValueError(f"FE4 selection '{FE4_SEL}' returned 0 atoms.")

    # Distance matrix: shape (n_fmn_atoms, n_fe4_atoms)
    dmat = distance_array(fmn.positions, fe4_atoms.positions)
    min_dist = float(np.min(dmat))

    # Identify which fe4 atom is closest
    closest_idx = int(np.unravel_index(np.argmin(dmat), dmat.shape)[1])
    closest_fe4 = fe4_atoms[closest_idx]

    # Extract some identifying info about that fe4 atom/cluster
    # segid usually corresponds to chain for many PDBs; if empty, we leave it as "?"
    chain = closest_fe4.segid.strip() if hasattr(closest_fe4, "segid") and closest_fe4.segid.strip() else "?"
    resid = closest_fe4.resid
    resname = closest_fe4.resname

    return min_dist, chain, resid, resname


def main():
    files = sorted(glob.glob(STRUCTURE_GLOB))
    if not files:
        raise SystemExit(f"No structures matched glob pattern: {STRUCTURE_GLOB}")

    print(f"Found {len(files)} structures. Computing FMN–fe4 distances...")

    results = []

    for fname in files:
        print(f"Processing: {fname}")
        u = mda.Universe(fname)

        try:
            dist, chain, resid, resname = fmn_fe4_min_distance(u)
        except ValueError as e:
            print(f"  [WARNING] Skipping {fname}: {e}")
            continue

        model_name = os.path.basename(fname)
        results.append((model_name, dist, chain, resid, resname))

        print(f"  Min distance(FMN–fe4) = {dist:.3f} Å  "
              f"(closest fe4: {resname} resid {resid}, chain {chain})")

    # Write CSV
    with open(OUTPUT_CSV, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "model",
            "min_dist_FMN_fe4_Angstrom",
            "closest_fe4_chain",
            "closest_fe4_resid",
            "closest_fe4_resname",
        ])
        writer.writerows(results)

    print(f"\nDone. Wrote {len(results)} distances to '{OUTPUT_CSV}'.")


if __name__ == "__main__":
    main()
