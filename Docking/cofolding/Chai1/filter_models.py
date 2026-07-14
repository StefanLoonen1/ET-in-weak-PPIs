#!/usr/bin/env python3
import glob
import os
import csv

import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

# ========= USER SETTINGS =========

# Glob pattern for your models (adjust as needed)
STRUCTURE_GLOB = "./pdbs_ABC_pdb/*.pdb"

# Selections: force FMN:N5 and SF4:FE4
N5_SEL  = "resname LIG and name N4_1"
FE4_SEL = "resname LIG and name FE4_"

# Output CSV
OUTPUT_CSV = "N5_FE4_mindist_Chai1.csv"

# =================================


def n5_fe4_min_distance(universe: mda.Universe):
    """
    Return the minimum distance between FMN atom N5 and any SF4 atom FE4.
    Also return identifying info for the closest FE4 atom.
    """
    n5 = universe.select_atoms(N5_SEL)
    fe4_atoms = universe.select_atoms(FE4_SEL)

    # Hard checks (fail loudly if naming is off)
    if len(n5) != 1:
        raise ValueError(
            f"N5 selection '{N5_SEL}' returned {len(n5)} atoms (expected exactly 1). "
            "Check FMN atom naming in the PDB."
        )
    if len(fe4_atoms) == 0:
        raise ValueError(f"FE4 selection '{FE4_SEL}' returned 0 atoms. Check SF4/FE4 naming in the PDB.")

    # Distance matrix shape: (1, n_fe4)
    dmat = distance_array(n5.positions, fe4_atoms.positions)  # Å
    min_dist = float(np.min(dmat))

    # Closest FE4
    closest_idx = int(np.argmin(dmat))  # since first dimension is 1
    closest_fe4 = fe4_atoms[closest_idx]

    chain = closest_fe4.segid.strip() if getattr(closest_fe4, "segid", "").strip() else "?"
    resid = int(closest_fe4.resid)
    resname = str(closest_fe4.resname)

    return min_dist, chain, resid, resname


def main():
    files = sorted(glob.glob(STRUCTURE_GLOB))
    if not files:
        raise SystemExit(f"No structures matched glob pattern: {STRUCTURE_GLOB}")

    print(f"Found {len(files)} structures. Computing N5–FE4 distances...")

    results = []
    for fname in files:
        print(f"Processing: {fname}")
        u = mda.Universe(fname)

        try:
            dist, chain, resid, resname = n5_fe4_min_distance(u)
        except ValueError as e:
            print(f"  [WARNING] Skipping {fname}: {e}")
            continue

        model_name = os.path.basename(fname)
        results.append((model_name, dist, chain, resid, resname))

        print(f"  Min distance(N5–FE4) = {dist:.3f} Å  "
              f"(closest FE4: {resname} resid {resid}, chain {chain})")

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
