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
│   ├── *.frcmod                AMBER force field modifications
│   └── refitted_charges/       +1 charges refitted in the optimized BS state (see notes below)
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

## Notes on the [4Fe–4S] parameters

- **+1 charges.** The Merz–Kollman single point used to fit the +1 RESP charges converged to a broken-symmetry
  solution 15.3 kcal/mol above the optimized state. Charges refitted in the optimized state are in
  `4Fe_4S_oneplus/refitted_charges/` (see its README). They change the FldA–IspG MM/GBSA binding free energy of the
  post-transfer trajectories by −0.3 kcal/mol. The production simulations used the original charges in `tleap_files/`.
- **Unique iron.** The iron without a cysteine ligand (FE4) is treated as unligated. In the substrate-bound crystal
  structure 4G9P, MEcPP coordinates this iron (1.97 Å); this bond is not represented in the parameters.
- **Atom naming.** FE1 is bound by Cys273, FE2 by Cys270 and FE3 by Cys305; FE4 has no cysteine ligand. Atom names
  in the crystal structures differ, so map irons by their cysteine when comparing.
- The parameters were derived and tested for *E. coli* IspG. They are in principle transferable to other proteins
  with this three-cysteine coordination environment, but should be validated for the system at hand.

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
`fes_parameter_analysis/`. The `.xvg` time series plotted in Fig. 2C–E are in
`Outputs/FEO_parameter_test/` and `Outputs/FER_parameter_test/` (read by `Analysis/Figure2/Figure2.ipynb`).

See `Testing_FeS_parameters/README_FES_PARAMETER_PIPELINE.md` for full details.

## Final files

All `.lib` and `.frcmod` files used in production are collected in `tleap_files/`.
The condition-specific copies in `Initialization/<condition>/` were derived from
these files.

## Raw data

The raw Gaussian output and MCPB.py working directories of the [4Fe–4S] parameterization,
and the trajectories of the validation MD runs, are archived at 4TU.ResearchData
(DOI [10.4121/972d06c3-9cde-4e82-bd8e-e15624fc3e09](https://doi.org/10.4121/972d06c3-9cde-4e82-bd8e-e15624fc3e09)).
