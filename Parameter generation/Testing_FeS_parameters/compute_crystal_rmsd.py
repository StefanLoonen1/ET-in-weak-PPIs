#!/usr/bin/env python3
"""
Compute FeS cluster RMSD vs. a crystal SF4 reference for each MD frame.

Superposition is applied to the cluster atoms themselves (Kabsch algorithm)
before measuring RMSD.  Fe and S atoms are treated in separate permutation
groups to handle any difference in Fe/S numbering conventions between the
crystal and the simulation topology.

Output is a GROMACS-style XVG file with columns: time (ps), RMSD (Å).
Both cluster sites of the homodimer are processed and the per-frame RMSD
is averaged over sites.

Usage
-----
    python compute_crystal_rmsd.py \\
        --tpr  npt.tpr \\
        --xtc  md_whole_nojump_100.xtc \\
        --crystal  ../../../../../../IspG/WP0_clean/Structure_generation/Crystal_structures_IspG/2y0f.pdb \\
        --cluster-resname FER \\
        --out  data/fes_RMSD_crystal_FER.xvg
"""

from __future__ import annotations

import argparse
from itertools import permutations
from pathlib import Path

import numpy as np

try:
    import MDAnalysis as mda
except ImportError:
    raise SystemExit(
        "MDAnalysis is required.  Activate your analysis environment and rerun."
    )


# ── Geometry helpers ─────────────────────────────────────────────────────────

def kabsch_rmsd(mob: np.ndarray, ref: np.ndarray) -> float:
    """RMSD of *mob* vs *ref* after optimal least-squares superposition."""
    mob_c = mob - mob.mean(axis=0)
    ref_c = ref - ref.mean(axis=0)
    cov   = mob_c.T @ ref_c
    V, _, Wt = np.linalg.svd(cov)
    d = np.sign(np.linalg.det(V @ Wt))
    R = V @ np.diag([1.0, 1.0, d]) @ Wt
    diff = (mob_c @ R) - ref_c
    return float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))


def sym_rmsd(mob: np.ndarray, ref: np.ndarray, n_fe: int, n_s: int) -> float:
    """
    Minimum Kabsch RMSD over all independent permutations of the four Fe
    atoms and the four inorganic S atoms.  This makes the comparison
    invariant to differences in atom-numbering conventions between crystal
    structures and simulation topologies.
    """
    fe_mob, s_mob = mob[:n_fe], mob[n_fe:]
    best = float("inf")
    for fe_perm in permutations(range(n_fe)):
        fe_p = fe_mob[list(fe_perm)]
        for s_perm in permutations(range(n_s)):
            s_p = s_mob[list(s_perm)]
            r = kabsch_rmsd(np.vstack([fe_p, s_p]), ref)
            if r < best:
                best = r
    return best


# ── Main ─────────────────────────────────────────────────────────────────────

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tpr",             required=True,  type=Path,
                   help="GROMACS TPR file")
    p.add_argument("--xtc",             required=True,  type=Path,
                   help="Trajectory (md_whole_nojump_100.xtc)")
    p.add_argument("--crystal",         required=True,  type=Path,
                   help="Crystal PDB containing SF4 (resname SF4)")
    p.add_argument("--cluster-resname", required=True,
                   help="Residue name of FeS cluster in simulation (FER or FEO)")
    p.add_argument("--crystal-chain",   default="A",
                   help="Chain ID of the SF4 reference site (default: A)")
    p.add_argument("--out",             required=True,  type=Path,
                   help="Output XVG file path")
    p.add_argument("--stride",          default=1, type=int,
                   help="Frame stride (default: 1)")
    p.add_argument("--no-sym",          action="store_true",
                   help="Skip permutation symmetry (faster, assumes matching atom order)")
    return p.parse_args()


def load_crystal_reference(
    crystal_pdb: Path, chain: str
) -> tuple[np.ndarray, int, int]:
    """
    Load Fe and S coordinates of one SF4 site from the crystal PDB.

    Returns
    -------
    ref_pos : (8, 3) array  [4 Fe rows then 4 S rows]
    n_fe    : 4
    n_s     : 4
    """
    ref_u  = mda.Universe(str(crystal_pdb))

    # Try chain-specific selection first; fall back to taking the first 8 atoms
    ref_cl = ref_u.select_atoms(f"resname SF4 and segid {chain}")
    if ref_cl.n_atoms == 0:
        ref_cl = ref_u.select_atoms("resname SF4")
    if ref_cl.n_atoms == 0:
        raise SystemExit(f"No SF4 atoms found in {crystal_pdb}")

    # Take only the first complete cluster (8 atoms)
    ref_fe = ref_cl.select_atoms("name FE1 FE2 FE3 FE4")[:4]
    ref_s  = ref_cl.select_atoms("name S1 S2 S3 S4")[:4]

    if ref_fe.n_atoms != 4 or ref_s.n_atoms != 4:
        raise SystemExit(
            f"Expected 4 Fe and 4 S atoms in crystal chain {chain}; "
            f"found {ref_fe.n_atoms} Fe and {ref_s.n_atoms} S."
        )

    ref_pos = np.vstack([ref_fe.positions, ref_s.positions]).astype(np.float64)
    return ref_pos, 4, 4


def main() -> None:
    args = parse_args()

    ref_pos, n_fe, n_s = load_crystal_reference(args.crystal, args.crystal_chain)

    u       = mda.Universe(str(args.tpr), str(args.xtc))
    mob_fe  = u.select_atoms(f"resname {args.cluster_resname} and name FE1 FE2 FE3 FE4")
    mob_s   = u.select_atoms(f"resname {args.cluster_resname} and name S1 S2 S3 S4")

    if mob_fe.n_atoms == 0:
        raise SystemExit(
            f"No '{args.cluster_resname}' Fe atoms found in {args.tpr}."
        )

    n_sites = mob_fe.n_atoms // n_fe
    if mob_fe.n_atoms % n_fe != 0:
        raise SystemExit(
            f"Fe atom count ({mob_fe.n_atoms}) not a multiple of {n_fe}."
        )

    args.out.parent.mkdir(parents=True, exist_ok=True)

    with open(args.out, "w") as fh:
        fh.write(f"# FeS cluster RMSD vs. crystal ({args.crystal.name}, chain {args.crystal_chain})\n")
        fh.write(f"# Simulation cluster resname : {args.cluster_resname}\n")
        fh.write(f"# Number of cluster sites    : {n_sites}\n")
        fh.write(f"# Permutation symmetry       : {'off' if args.no_sym else 'on'}\n")
        fh.write("@    title \"FeS cluster RMSD vs. crystal\"\n")
        fh.write("@    xaxis label \"Time (ps)\"\n")
        fh.write("@    yaxis label \"RMSD (Angstrom)\"\n")
        fh.write("@ TYPE xy\n")

        for ts in u.trajectory[:: args.stride]:
            fe_pos = mob_fe.positions.astype(np.float64)
            s_pos  = mob_s.positions.astype(np.float64)

            site_rmsds = []
            for i in range(n_sites):
                mob_pos = np.vstack([
                    fe_pos[i * n_fe : (i + 1) * n_fe],
                    s_pos[ i * n_s  : (i + 1) * n_s ],
                ])
                if args.no_sym:
                    r = kabsch_rmsd(mob_pos, ref_pos)
                else:
                    r = sym_rmsd(mob_pos, ref_pos, n_fe, n_s)
                site_rmsds.append(r)

            fh.write(f"{ts.time:.3f}  {float(np.mean(site_rmsds)):.6f}\n")

    print(f"Written: {args.out}")


if __name__ == "__main__":
    main()
