#!/usr/bin/env python3
from pathlib import Path
import gemmi

INDIR = Path(".")          # adjust
PATTERN = "pred.rank_*.cif"
OUTDIR = Path("./pdbs_ABC_pdb")     # adjust
OUTDIR.mkdir(parents=True, exist_ok=True)

for cif in sorted(INDIR.glob(PATTERN)):
    st = gemmi.read_structure(str(cif))
    out = OUTDIR / (cif.stem + ".pdb")
    st.write_pdb(str(out))  # preserves hetero atoms as HETATM
    print(f"[OK] {cif.name} -> {out}")
