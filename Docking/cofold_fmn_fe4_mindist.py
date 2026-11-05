#!/usr/bin/env python
"""
Minimum distance between any FMN heavy atom and the cluster atoms named FE4, for the cofolding models
(Chai-1, Boltz-2): the same metric as the HDOCK/ZDOCK tables and the paper's filter.

The cofolding outputs name every ligand LIG, so FMN is recognised as the HETATM group (per chain) that contains
phosphorus and at least 31 heavy atoms; the FE4 atoms are the Fe atoms whose name starts with FE4.
The earlier tables measured from FMN N5 only (kept as N5_FE4_mindist_Chai1.csv / N5_fe4_mindist_Boltz2.csv).

usage: python cofold_fmn_fe4_mindist.py       (writes fmn_fe4_mindist_{Chai1,Boltz2}.csv next to this script)
The Chai-1 PDBs are made from the .cif files with cofolding/Chai1/cif_pdb_v2.py (output pdbs_ABC_pdb/).
"""
import csv
import glob
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# ============================== INPUTS =====================================
SETS = {
    "fmn_fe4_mindist_Chai1.csv": os.path.join(HERE, "cofolding", "Chai1", "pdbs_ABC_pdb", "pred.rank_*.pdb"),
    "fmn_fe4_mindist_Boltz2.csv": os.path.join(HERE, "cofolding", "Boltz2", "predictions", "dock_IspG_FldA_model_*.pdb"),
}
OUT_DIR = HERE
# ===========================================================================


def element(line):
    e = line[76:78].strip()
    return (e or line[12:16].strip()[0]).upper()


def mindist(path):
    groups = {}
    for l in open(path):
        if l.startswith("HETATM") and element(l) != "H":
            groups.setdefault(l[21], []).append((l[12:16].strip().upper(), element(l), l[17:20].strip(),
                                                 np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])))
    fmn = [g for g in groups.values() if any(a[1] == "P" for a in g) and len(g) >= 31]
    assert len(fmn) == 1, (path, len(fmn))
    F = np.array([a[3] for a in fmn[0]])
    best = None
    for ch, g in groups.items():
        for name, el, resn, x in g:
            if el == "FE" and name.startswith("FE4"):
                d = float(np.linalg.norm(F - x, axis=1).min())
                if best is None or d < best[0]:
                    best = (d, ch, 1, resn)
    assert best, path
    return best


def main():
    for out, pattern in SETS.items():
        rows = []
        for f in sorted(glob.glob(pattern)):
            d, ch, resid, resn = mindist(f)
            rows.append((os.path.basename(f), d, ch, resid, resn))
            print(f"{os.path.basename(f)}: {d:.2f} A (chain {ch})")
        with open(os.path.join(OUT_DIR, out), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["model", "min_dist_FMN_fe4_Angstrom", "closest_fe4_chain", "closest_fe4_resid",
                        "closest_fe4_resname"])
            w.writerows(rows)
        print("wrote", os.path.join(OUT_DIR, out))


if __name__ == "__main__":
    main()
