# IspG–FldA electron transfer complex

Computational study of the interaction between the iron–sulphur enzyme IspG and
the flavodoxin FldA, the physiological electron donor that reduces the [4Fe–4S]
cluster during the MEP pathway of isoprenoid biosynthesis.

## Scientific questions

1. **Fig. 1** — Which computational method best reproduces the open/closed
   conformations of IspG, and which docking poses are electron-transfer
   competent?
2. **Fig. 2** — Are the derived [4Fe–4S] and FMN force-field parameters stable
   in MD simulation?
3. **Fig. 3** — Does FldA preferentially interact with substrate-free (open) or
   substrate-bound (closed) IspG?
4. **Fig. 4** — Does the redox state of FMN (NHQ vs NSQ) modulate the
   IspG–FldA interaction?

## Directory structure

```
ET in weak PPIs/
├── Structure generation/   ← Fig. 1A–C: structure models and RMSD benchmarking
│   ├── FldA/               ← FldA crystal structure, AlphaFold3 predictions
│   ├── IspG/               ← IspG crystal structures, homology models, cofolding predictions
│   └── Dimer_building/     ← IspG homodimer constructs
│
├── Parameter generation/   ← Fig. 2B–E: FeS/FMN/MEcPP force-field derivation
│   ├── FMN/                ← RESP charges for all FMN redox states
│   ├── 4Fe_4S_oneplus/     ← [4Fe–4S]+ (reduced) parameters
│   ├── 4Fe_4S_twoplus/     ← [4Fe–4S]2+ (oxidised) parameters
│   ├── MEcPP/              ← Substrate cofactor parameters
│   ├── RESP_charge_assignment/ ← RESP fitting pipeline
│   ├── Testing_FeS_parameters/ ← Validation MD runs and analysis
│   └── tleap_files/        ← Final .lib and .frcmod files used in production
│
├── Docking/                ← Fig. 1D–F: docking, filtering, HADDOCK scoring
│
├── Initialization/         ← MD system preparation (conditions × replicates)
│   ├── <condition>/        ← e.g. nhq_open/, nhq_closed/, nsq_open/
│   │   └── rep1/ rep2/ rep3/  ← GROMACS run directories
│   └── preprocessing/      ← Input PDB preparation and protonation
│
├── Outputs/                ← Per-condition analysis data
│   ├── <condition>/        ← e.g. nhq_open/, nhq_closed/, nsq_open/
│   │   └── rep1/ rep2/ rep3/  ← .xvg time series, MMGBSA, salt bridge TSVs
│   ├── FEO_parameter_test/ ← [4Fe–4S]2+ parameter validation .xvg data
│   ├── FER_parameter_test/ ← [4Fe–4S]+ parameter validation .xvg data
│   └── pathways_data.csv   ← EHPath electron pathway results
│
└── Analysis/               ← Trajectory analysis and figure generation
    ├── Figure1/            ← Fig. 1 notebook (structure benchmarking, docking filter)
    ├── Figure2/            ← Fig. 2 notebook (force-field parameter stability)
    ├── Figure3/            ← Fig. 3 notebook (interface contacts, ET coupling)
    ├── Figure4/            ← Fig. 4 notebook (redox-state effects)
    └── scripts/            ← Reusable analysis scripts
        ├── shared/         ← Common Python utilities (constants, plot helpers, MDAnalysis wrappers)
        ├── clustering/     ← TICA + FEL + DBSCAN cluster analysis
        ├── misc_plots/     ← Marcus ET rates, cluster MMGBSA
        └── EHpath/         ← Electron/hole pathway analysis (EHPath engine)
```

## Conditions simulated

Three conditions are included in this repository (nhq_closed, nhq_open, nsq_open),
representing the FMN hydroquinone and semiquinone states in open and closed IspG.

| Label      | FMN state    | [4Fe–4S] state | IspG conf. |
|------------|-------------|-----------------|------------|
| nsq_open   | Semiquinone | +1              | Open       |
| nhq_open   | Hydroquinone| +1              | Open       |
| nhq_closed | Hydroquinone| +1              | Closed     |

Three independent replicates (rep1, rep2, rep3) per condition.

## Reproducing figures

Each subdirectory contains a README with usage instructions. The Jupyter notebooks
in `Analysis/Figure*/` reproduce the paper figures and import shared utilities from
`Analysis/scripts/shared/`.

## Dependencies

| Package       | Purpose                                      |
|---------------|----------------------------------------------|
| MDAnalysis    | Trajectory reading, distance/contact analysis|
| deeptime      | TICA (time-lagged ICA) dimensionality reduction|
| mdtraj        | Trajectory streaming for TICA clustering     |
| scikit-learn  | DBSCAN clustering                            |
| parmed        | Amber → GROMACS topology conversion         |
| pyarrow       | Partitioned Parquet cache (large .xvg data)  |
| matplotlib    | All plotting                                 |
| numpy / pandas| Numerics and data frames                     |
| pymol         | PDB sanitisation (optional, for cluster analysis)|
