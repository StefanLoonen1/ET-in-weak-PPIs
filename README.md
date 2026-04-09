# WP0 — IspG–FldA electron transfer complex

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
WP0_clean/
├── shared/                 ← shared Python utilities (import from here)
│   ├── constants.py        ← colour palette, condition lists, MDAnalysis selectors
│   ├── plot_utils.py       ← savefig, set_pub_style, plot_box_by_group
│   ├── mda_tools.py        ← MDAnalysis wrappers (distances, RMSD, contacts, SASA)
│   ├── pdb_tools.py        ← PDB repair, PyMOL sanitisation, deterministic cache path
│   ├── physics.py          ← Marcus ET rate, beta-decay coupling
│   ├── file_io.py          ← TSV/Parquet save+load helpers
│   └── amber_to_gromacs.py ← Amber → GROMACS topology conversion (single copy)
│
├── Structure_generation/   ← Fig. 1A–C: structure models and RMSD benchmarking
├── Parameter_generation/   ← Fig. 2B–E: FeS/FMN/MEcPP force-field derivation
├── Docking/                ← Fig. 1D–F: docking, filtering, HADDOCK scoring
├── Initialization/         ← MD system preparation (all conditions × replicates)
├── Analysis/               ← Trajectory analysis
│   ├── clustering/         ← TICA/PCA, FEL, cluster representatives
│   ├── misc_plots/
│   │   ├── marcus_equation/  ← Fig. 3J, 4: ET rate calculations
│   │   └── cluster_mmgbsa/   ← cluster-level MMGBSA + ET rate vs distance
│   └── EHpath/             ← Fig. 3K: electron/hole pathway analysis
└── Outputs/                ← Final figures and tables
    ├── contact_pipeline/   ← Fig. 3A–H, 4A–G: interface contact measurements
    ├── visualization/      ← PyMOL scenes and FMN state renderings
    ├── verify_MIC/         ← PBC artefact screening (quality control)
    └── archive/            ← Deprecated v1 interaction-typing scripts (kept for reproducibility)
```

## Conditions simulated

| Label      | FMN state    | [4Fe–4S] state | IspG conf. |
|------------|-------------|-----------------|------------|
| ox_open    | Oxidised    | +2              | Open       |
| ox_closed  | Oxidised    | +2              | Closed     |
| nsq_open   | Semiquinone | +1              | Open       |
| nsq_closed | Semiquinone | +1              | Closed     |
| nhq_open   | Hydroquinone| +1              | Open       |
| nhq_closed | Hydroquinone| +1              | Closed     |
| asq_open   | Semiquinone | +2              | Open       |
| asq_closed | Semiquinone | +2              | Closed     |
| ahq_open   | Hydroquinone| +2              | Open       |
| ahq_closed | Hydroquinone| +2              | Closed     |

Three independent replicates (rep1, rep2, rep3) for each condition.
Outlier replicates excluded from cross-condition analyses:
asq_closed/rep3, nhq_closed/rep1, ox_closed/rep3
(see `shared/constants.py → OUTLIER_REPLICATES`).

## Reproducing figures

Each subdirectory contains a README with the exact command to re-run its scripts.
Scripts import shared utilities via `from shared.xxx import yyy`; make sure
the repo root (`WP0_clean/`) is on `PYTHONPATH`:

```bash
export PYTHONPATH=/path/to/WP0_clean:$PYTHONPATH
```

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
