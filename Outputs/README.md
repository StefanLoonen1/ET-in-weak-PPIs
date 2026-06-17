# Outputs

Per-condition and per-replicate analysis data produced from the MD trajectories.
Scripts that generate this data live in `Analysis/scripts/`.

## Layout

```
Outputs/
├── <condition>/              e.g. nhq_closed/, nhq_open/, nsq_open/
│   ├── measure_contacts.sh   SLURM job script for contact measurements
│   └── rep1/ rep2/ rep3/
│       ├── data/             .xvg time series (RMSD, RMSF, min distances)
│       ├── <cond>_<rep>_MMGBSA.csv / .dat   MM/GBSA binding energies
│       ├── <cond>_<rep>_MMGBSA_decomp.dat   Per-residue decomposition
│       ├── saltbridge_chain_timeseries.tsv   Salt bridge occupancy per chain
│       ├── sb_concurrent_stats.tsv           Concurrent salt bridge statistics
│       ├── sb_concurrent_ts.tsv              Concurrent salt bridge time series
│       ├── analysis.sh                       GROMACS analysis commands
│       ├── gromos_cluster.sh                 GROMOS clustering script
│       ├── mmgbsa.sh                         MM/GBSA calculation script
│       └── reextract_clusters.sh             Cluster representative extraction
│
├── FEO_parameter_test/       [4Fe–4S]2+ (oxidised) parameter validation data
│   └── *.xvg                 Bond lengths, RMSD, cluster RMSD time series
├── FER_parameter_test/       [4Fe–4S]+ (reduced) parameter validation data
│   └── *.xvg
│
└── pathways_data.csv         EHPath electron pathway results (Fig. 3K)
```

## Per-replicate data

Each `rep*/` directory contains:

| File pattern | Description |
|---|---|
| `RMSD_*.xvg` | Backbone RMSD of IspG and FldA vs. starting structure |
| `RMSF_*.xvg` | Per-residue RMSF |
| `mindis_*.xvg` | FMN–[4Fe–4S] minimum heavy-atom distance |
| `*_MMGBSA.csv` | Total MM/GBSA binding free energy per frame |
| `*_MMGBSA_decomp.dat` | Per-residue MM/GBSA decomposition |
| `saltbridge_chain_timeseries.tsv` | Salt bridge occupancy for chain A and B |
| `sb_concurrent_ts.tsv` | Number of simultaneously formed salt bridges |

## FeS parameter test data

`FEO_parameter_test/` and `FER_parameter_test/` contain `.xvg` output from
short validation MD runs used to assess the derived [4Fe–4S] force field parameters
(Fig. 2). These feed into the `Analysis/Figure2/Figure2.ipynb` notebook.

## Generating outputs

Contact measurements are run via the per-condition SLURM script:

```bash
sbatch Outputs/nhq_closed/measure_contacts.sh
```

MMGBSA and clustering scripts in each `rep*/` directory are called from their
respective shell scripts and require a GROMACS + AmberTools environment.
