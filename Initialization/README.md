# Initialization

Converts the selected docking poses into GROMACS-ready MD systems for each
condition (FMN redox state × IspG conformation) and replicate.

## Layout

```
Initialization/
├── <condition>/              e.g. nhq_closed/, nhq_open/, nsq_open/
│   ├── C1O.lib / C2O.lib / C3O.lib    Coordinating cysteine force field libraries
│   ├── FMN_*.frcmod / FeS_*.frcmod    Custom force field parameters for this condition
│   ├── MEcPP.frcmod / MEcPP.mol2
│   ├── MOL_tleap.in                   tleap input for system building
│   ├── <condition>_dry.*              Amber dry system (prmtop, inpcrd, pdb)
│   ├── <condition>_solv.*             Solvated system (Amber prmtop/inpcrd + GROMACS .gro/.top)
│   └── rep1/ rep2/ rep3/              GROMACS run directories (one per replicate)
│       └── production.sh              SLURM HPC job submission script
│
└── preprocessing/            Input PDB preparation (protonation, repair, numbering)
    ├── IspG_FldA_open/closed.pdb      Docking pose used as input
    ├── open/closed_amber.pdb          PROPKA-protonated structure
    ├── *_renum.txt                    Residue renumbering tables (PDB → GROMACS)
    ├── amber_to_gromacs.py            Amber → GROMACS topology conversion utility
    └── README.md                      Preprocessing step-by-step documentation
```

## System building pipeline

1. **Protonation** (`preprocessing/`) — PROPKA assigns histidine protonation
   states; non-standard residues are added separately.

2. **tleap** — builds the solvated AMBER system using ff19SB (protein),
   OPC (water), and custom parameters from `Parameter generation/tleap_files/`.
   The `*_dry.*` files are the gas-phase topology; `*_solv.*` includes the
   periodic water box.

3. **Amber → GROMACS conversion** — `preprocessing/amber_to_gromacs.py` (wraps
   ParmEd) converts the Amber topology and coordinates to GROMACS format:

   ```bash
   python Initialization/preprocessing/amber_to_gromacs.py \
       <condition>_solv.prmtop <condition>_solv.inpcrd <condition>_solv
   ```

4. **HPC submission** — each `rep*/production.sh` submits a 1 µs GPU-accelerated
   GROMACS run to SLURM:

   ```bash
   sbatch Initialization/nhq_closed/rep1/production.sh
   ```

## Key GROMACS parameters

| Setting | Value |
|---------|-------|
| Production length | 1 µs |
| Electrostatics | PME |
| Timestep | 2 fs |
| Trajectory output | every 10 ps |
| Restart files | every 100 ns |
| Ensemble | NPT (Parrinello–Rahman barostat, V-rescale thermostat) |

## Conditions

See the root `README.md` for the full condition table. Each condition folder
contains three replicates with independent random velocity seeds.
The `*_renum.txt` files document the mapping from PDB residue numbers to the
sequential Amber/GROMACS numbering, produced during preprocessing (see
`preprocessing/README.md`) and used when interpreting the interface-contact
measurements in `Outputs/measure_contacts.py`.
