#!/usr/bin/env python3
"""
Fill missing residues in a crystal structure using MODELLER.

Usage:
  python fill_missing_with_modeller.py \
      --template template.pdb \
      --fasta target.fasta \
      --out filled.pdb
"""

import argparse
import os
import sys

from modeller import Environ, Alignment, Model
from modeller.automodel import AutoModel, refine


def read_single_fasta_sequence(fasta_path: str) -> str:
    seq_lines = []
    with open(fasta_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                continue
            seq_lines.append(line)
    if not seq_lines:
        raise ValueError(f"No sequence found in FASTA: {fasta_path}")
    return "".join(seq_lines).upper()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--template", required=True, help="Template PDB (crystal structure).")
    ap.add_argument("--fasta", required=True, help="Target sequence in FASTA format.")
    ap.add_argument("--out", default="filled.pdb", help="Output PDB filename.")
    ap.add_argument("--workdir", default="modeller_fill_work", help="Working directory.")
    args = ap.parse_args()

    template_pdb = os.path.abspath(args.template)
    fasta_path = os.path.abspath(args.fasta)
    out_pdb = os.path.abspath(args.out)
    workdir = os.path.abspath(args.workdir)

    if not os.path.isfile(template_pdb):
        raise FileNotFoundError(template_pdb)
    if not os.path.isfile(fasta_path):
        raise FileNotFoundError(fasta_path)

    os.makedirs(workdir, exist_ok=True)
    os.chdir(workdir)

    env = Environ()
    env.io.atom_files_directory = [os.path.dirname(template_pdb), "."]

    target_seq = read_single_fasta_sequence(fasta_path)

    aln = Alignment(env)

    template_code = "template"
    tmpl = Model(env, file=template_pdb)

    aln.append_model(tmpl, atom_files=template_pdb, align_codes=template_code)

    # Append target sequence (no keyword args here) and name it
    aln.append_sequence(target_seq)
    aln[-1].code = "target"
    aln[-1].name = "target"

    # Align target to template using structure-aware alignment
    aln.align2d()

    aln_file = "template_target.ali"
    aln.write(file=aln_file, alignment_format="PIR")

    class MyModel(AutoModel):
        pass

    a = MyModel(env, alnfile=aln_file, knowns=template_code, sequence="target")
    a.starting_model = 1
    a.ending_model = 1

    # Light refinement (fast; missing parts can be floppy/disordered)
    a.md_level = refine.very_fast

    a.make()

    produced = "target.B99990001.pdb"
    if not os.path.isfile(produced):
        pdbs = [p for p in os.listdir(".") if p.lower().endswith(".pdb")]
        if not pdbs:
            raise RuntimeError("MODELLER did not produce a PDB file.")
        produced = max(pdbs, key=os.path.getmtime)

    with open(produced, "r", encoding="utf-8") as src, open(out_pdb, "w", encoding="utf-8") as dst:
        dst.write(src.read())

    print(f"✔ Filled structure written to: {out_pdb}")
    print(f"  Working directory: {workdir}")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)
