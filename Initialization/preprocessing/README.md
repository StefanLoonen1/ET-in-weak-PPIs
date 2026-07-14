# preprocessing

Input PDB preparation for the MD systems: protonation state assignment, structure
repair, and residue renumbering. These files feed into the `tleap` system-building
step described in `../README.md`.

## Files

| File | Description |
|------|-------------|
| `IspG_FldA_open.pdb` / `IspG_FldA_closed.pdb` | Raw docking pose (input to protonation) |
| `open.pdb` / `closed.pdb` | Cleaned single-chain structure for PROPKA |
| `open_amber.pdb` / `closed_amber.pdb` | PROPKA-protonated structure |
| `open_amber.pqr` / `closed_amber.pqr` | PROPKA output with charges and radii |
| `*_nonprot.pdb` | Non-protein residues extracted for separate parameterisation |
| `*_renum.txt` | Residue number mapping: original PDB numbering → Amber sequential |
| `*_sslink` | Disulphide bond definitions for tleap |
| `*_input.pdb` | Final cleaned PDB passed to tleap |
| `amber_to_gromacs.py` | ParmEd-based Amber → GROMACS topology converter |
| `leap.log` | tleap log from the last system-building run |

## Protonation

Titratable-residue protonation states were assigned at pH 7.0 with PDB2PQR
(AmberTools25), which uses PROPKA internally for the titration-state
calculation. The output `.pqr` file was used to identify HIE/HID/HIP
assignments, which were then applied manually to the input PDB before passing
it to `tleap`.

## Amber → GROMACS conversion

```bash
python amber_to_gromacs.py \
    <condition>_solv.prmtop \
    <condition>_solv.inpcrd \
    <condition>_solv
```

Writes `<condition>_solv.gro` and `<condition>_solv_gro.top`.
Requires ParmEd (`conda install -c conda-forge parmed`).

## Residue renumbering

The `*_renum.txt` files map the original PDB residue numbers (which may be
non-sequential due to gaps or insertions) to the sequential Amber/GROMACS
numbering. These tables are used when interpreting output from the
interface-contact measurement script (`Outputs/measure_contacts.py`) to
correctly select residues by number.
