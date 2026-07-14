# Parameter generation

Derives custom AMBER force-field parameters for the three non-standard residues
in the system: FMN (multiple redox states), [4Fe–4S] cluster (two oxidation
states), and the MEcPP substrate. Parameters are validated by short MD runs
(Fig. 2C–E).

## Layout

```
Parameter generation/
├── FMN/                        FMN flavin mononucleotide parameters
│   ├── OX/ NHQ/ NSQ/ ASQ/ AHQ/  One folder per redox state
│   │   ├── *.com / *.log       Gaussian geometry optimisation and ESP input/output
│   │   ├── *.in / *.out        RESP charge fitting (antechamber)
│   │   ├── *.mol2              Partial charges and atom types
│   │   └── *.frcmod            AMBER force field modifications
│
├── 4Fe_4S_oneplus/             [4Fe–4S]+ (reduced, +1) cluster parameters
│   ├── *.com / *.log           Gaussian ESP generation (MK rerun)
│   ├── *.mol2                  Cluster and coordinating cysteine definitions
│   └── *.frcmod                AMBER force field modifications
│
├── 4Fe_4S_twoplus/             [4Fe–4S]2+ (oxidised, +2) cluster parameters
│   └── (same structure as oneplus)
│
├── MEcPP/                      Isoprenoid substrate cofactor
│   ├── MEcPP_MK_pop.log        Gaussian HF/6-31G* ESP for RESP
│   ├── MEcPP_MK_pop.mol2       RESP-fitted charges
│   ├── MEcPP.mol2              Final mol2 with adapted atom names
│   ├── MEcPP.frcmod            Missing parameters from parmchk2
│   └── description.md          Method summary
│
├── RESP_charge_assignment/     RESP charge fitting pipeline
│   ├── fix_fes_ac.py           Fix ANTECHAMBER output for FeS reduced/oxidised states
│   ├── generate_mol2_files.py  Mol2 generation helper
│   ├── run_pipeline.sh         Batch RESP fitting script
│   └── *.lib / *.in            tleap library and RESP input files
│
├── Testing_FeS_parameters/     Validation MD runs for FeS parameters
│   ├── fes_parameter_pipeline.py   Analysis script (bond lengths, RMSD, cluster RMSD)
│   ├── run_fes_parameter_pipeline.sh / .ps1   Launchers
│   ├── FEO/ FER/               Short MD runs for oxidised/reduced FeS
│   └── README_FES_PARAMETER_PIPELINE.md       Full pipeline documentation
│
└── tleap_files/                Final production-ready force field files
    ├── C1O.lib / C2O.lib / C3O.lib    Coordinating cysteine libraries (per cluster site)
    ├── FMN_nhq.frcmod / FMN_nsq.frcmod
    ├── FeS_oneplus.frcmod / FeS_twoplus.frcmod
    ├── MEcPP.frcmod / MEcPP.mol2
    └── MOL_tleap.in            Master tleap input for system building
```

## Methods summary

### FMN
Geometry optimised at B3LYP/6-31G*. ESP computed at HF/6-31G* (Merz–Kollman
scheme). RESP partial charges fitted with `antechamber -c resp`. Missing
bonded parameters generated with `parmchk2`.

### [4Fe–4S] cluster
ESP computed at UB3LYP with MK population analysis (`iop(6/50=1)` Gaussian
keyword). Coordinating cysteines (C1O, C2O, C3O) included in the charge-fitting
system to capture the metal–ligand polarisation. MCPB.py (Metal Center
Parameter Builder) used for the metal coordination geometry and Seminario
bonded-parameter derivation. Parameters validated against crystal structures
2y0f and 4g9p — see `Testing_FeS_parameters/`.

### MEcPP
Geometry optimised at B3LYP/6-31G*. RESP charges from HF/6-31G* MK ESP.
Atom names in the output mol2 adapted to match the PDB.

## RESP pipeline

```bash
cd "Parameter generation/RESP_charge_assignment/"
bash run_pipeline.sh
```

## FeS parameter validation

```bash
cd "Parameter generation/Testing_FeS_parameters/"
bash run_fes_parameter_pipeline.sh          # Linux
.\run_fes_parameter_pipeline.ps1            # PowerShell
```

Results (bond lengths, RMSD, internal distance RMSD) are written to
`fes_parameter_analysis/`. These feed into `Analysis/Figure2/Figure2.ipynb`.

See `Testing_FeS_parameters/README_FES_PARAMETER_PIPELINE.md` for full details.

## Final files

All `.lib` and `.frcmod` files used in production are collected in `tleap_files/`.
The condition-specific copies in `Initialization/<condition>/` were derived from
these files.
