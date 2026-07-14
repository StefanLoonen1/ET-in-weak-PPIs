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
│   ├── FldA/               ← FldA crystal structure, MODELLER C-terminal tail building
│   ├── IspG/               ← IspG crystal structures, homology models, folding predictions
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
│   ├── pathways_data.csv   ← Pathways results
|   └── pathways_scripts/   ← Scripts used to generate pathways_data.csv
|
└── Analysis/               ← Trajectory analysis and figure generation
    ├── Figure1/            ← Fig. 1 notebook (structure benchmarking, docking filter)
    ├── Figure2/            ← Fig. 2 notebook (force-field parameter stability)
    ├── Figure3/            ← Fig. 3 notebook (open vs. closed IspG–FldA complex)
    ├── Figure4/            ← Fig. 4 notebook (pre- vs. post-electron-transfer complex)
    ├── FigureS3/           ← Fig. S3 notebook (open/closed stability & interface); Table S2
    ├── FigureS4/           ← Fig. S4 notebook (ET coupling by replicate/cluster size)
    └── FigureS5/           ← Fig. S5 notebook (pre/post-transfer separation & stability)
```

## Conditions simulated

Three conditions are included in this repository (nhq_closed, nhq_open, nsq_open),
representing the FMN hydroquinone and semiquinone states in open and closed IspG.

| Label      | FMN state    | [4Fe–4S] state | IspG conf. |
|------------|-------------|-----------------|------------|
| nsq_open   | Semiquinone | +1              | Open       |
| nhq_open   | Hydroquinone| +2              | Open       |
| nhq_closed | Hydroquinone| +2              | Closed     |

Three independent replicates (rep1, rep2, rep3) per condition, ran for 1 microsecond.

## Reproducing figures

Each subdirectory contains a README with usage instructions. The Jupyter notebooks
in `Analysis/Figure*/` and `Analysis/FigureS*/` reproduce the main-text and
supplementary figures, respectively (see `Analysis/README.md` for the full
panel-to-notebook map).

## Dependencies

| Package       | Purpose                                      |
|---------------|----------------------------------------------|
| MDAnalysis    | Trajectory reading, distance/contact analysis|
| parmed        | Amber → GROMACS topology conversion         |
| pyarrow       | Partitioned Parquet cache (large .xvg data)  |
| matplotlib    | All plotting                                 |
| numpy / pandas| Numerics and data frames                     |
| PyMOL | Cα RMSD via CEalign (Fig. 1A model benchmarking); PDB sanitisation for cluster analysis |
