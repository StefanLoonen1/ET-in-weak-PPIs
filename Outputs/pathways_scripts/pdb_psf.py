#!/usr/bin/env python3
"""
Convert a PDB + topology file into a CHARMM .psf file using ParmEd.

Supported topology formats (auto-detected by extension):
  .prmtop / .parm7   → AMBER topology
  .top               → GROMACS topology
  .psf               → CHARMM PSF (pass-through re-save)

Usage:
    python pdb_top_to_psf.py -p input.pdb -t input.prmtop -o output.psf

Dependencies:
    pip install parmed
"""

import argparse
import os
import sys


# ── CLI ───────────────────────────────────────────────────────────────────────

def parse_args():
    parser = argparse.ArgumentParser(
        description="Convert PDB + topology (AMBER/GROMACS) to a CHARMM PSF."
    )
    parser.add_argument("-p", "--pdb", required=True,
                        help="Input PDB file (coordinates)")
    parser.add_argument("-t", "--top", required=True,
                        help="Input topology file (.prmtop, .parm7, or .top)")
    parser.add_argument("-o", "--output", required=True,
                        help="Output PSF file path")
    return parser.parse_args()


# ── Dependency check ──────────────────────────────────────────────────────────

def require_parmed():
    try:
        import parmed
        return parmed
    except ImportError:
        print("ERROR: ParmEd is not installed.")
        print("Install it with:  pip install parmed")
        sys.exit(1)


# ── Conversion ────────────────────────────────────────────────────────────────

def detect_format(top_file: str) -> str:
    ext = os.path.splitext(top_file)[1].lower()
    if ext in (".prmtop", ".parm7", ".top7"):
        return "amber"
    if ext in (".top",):
        return "gromacs"
    # Fallback: peek at the first line
    with open(top_file) as fh:
        first = fh.readline()
    if "%VERSION" in first or "%FLAG" in first:
        return "amber"
    if "[" in first or ";" in first:
        return "gromacs"
    return "amber"  # best guess


def load_topology(top_file: str, fmt: str, pmd):
    if fmt == "amber":
        print(f"  Format: AMBER prmtop")
        return pmd.load_file(top_file)
    else:
        print(f"  Format: GROMACS topology")
        top_dir = os.path.dirname(os.path.abspath(top_file))
        orig = os.environ.get("GMXLIB", "")
        paths = [p for p in orig.split(":") if p]
        if top_dir not in paths:
            paths.insert(0, top_dir)
        os.environ["GMXLIB"] = ":".join(paths)
        try:
            return pmd.gromacs.GromacsTopologyFile(top_file, parametrize=False)
        finally:
            os.environ["GMXLIB"] = orig


def convert(pdb_file: str, top_file: str, output_psf: str, pmd):
    fmt = detect_format(top_file)

    print(f"Loading topology : {top_file}")
    struct = load_topology(top_file, fmt, pmd)

    print(f"Loading coordinates: {pdb_file}")
    pdb = pmd.load_file(pdb_file)

    if len(struct.atoms) != len(pdb.atoms):
        raise ValueError(
            f"Atom count mismatch — topology: {len(struct.atoms)}, "
            f"PDB: {len(pdb.atoms)}"
        )

    # Transplant coordinates from PDB into topology structure
    for t_atom, p_atom in zip(struct.atoms, pdb.atoms):
        t_atom.xx = p_atom.xx
        t_atom.xy = p_atom.xy
        t_atom.xz = p_atom.xz

    print(f"\nStructure summary:")
    print(f"  Atoms     : {len(struct.atoms)}")
    print(f"  Residues  : {len(struct.residues)}")
    print(f"  Bonds     : {len(struct.bonds)}")
    print(f"  Angles    : {len(struct.angles)}")
    print(f"  Dihedrals : {len(struct.dihedrals)}")

    print(f"\nWriting PSF : {output_psf}")
    struct.save(output_psf, overwrite=True)
    print("Done.")


# ── Entry point ───────────────────────────────────────────────────────────────

def main():
    args = parse_args()

    for f in (args.pdb, args.top):
        if not os.path.isfile(f):
            print(f"ERROR: File not found: {f}")
            sys.exit(1)

    pmd = require_parmed()

    try:
        convert(args.pdb, args.top, args.output, pmd)
    except Exception as exc:
        print(f"\nERROR: {exc}")
        sys.exit(1)


if __name__ == "__main__":
    main()
